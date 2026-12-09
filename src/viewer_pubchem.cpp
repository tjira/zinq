/// PubChem compound search: name suggestions after a pause in typing and 3D structures downloaded through the zinq host.
#include "viewer_pubchem.hpp"
#include "viewer_state.hpp"

#include "imgui.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <sstream>
#include <thread>

/// Seconds without typing after which suggestions are requested, keeping the requests well below the PubChem rate limit.
static constexpr double kTypingPause = 0.3;

/// Seconds before suggestions are requested again after PubChem failed to answer, sparing a busy or unreachable server.
static constexpr double kRetryDelay = 2.0;

/// Shortest query sent for suggestions, below which PubChem mostly returns noise.
static constexpr size_t kMinQuery = 3;

/// Largest compound ID drawn by the surprise button, as the early PubChem records are mostly well-known small molecules with common names.
static constexpr int kRandomCids = 200000;

/// Compound IDs tried by the surprise button before giving up, since some IDs are retired or lack a 3D conformer and answer 404.
static constexpr int kRandomTries = 5;

/// Base URL of the PubChem REST services for name suggestions and compound records.
static const std::string kPubChem = "https://pubchem.ncbi.nlm.nih.gov/rest/";

/// Viewer error shown when a PubChem request fails before any response arrives.
static const char* const kOffline = "PubChem could not be reached, so the search needs an internet connection.";

/// Downloads a URL into a string through the HTTPS client of the zinq host, returning the HTTP status or a negative value on failure.
static int fetchUrl(const ViewerHost& host, const std::string& url, std::string& body) {
    const auto append = [](void* user, const char* data, size_t len) { static_cast<std::string*>(user)->append(data, len); };

    body.clear(); return host.fetch(host.ctx, url.c_str(), append, &body);
}

/// Percent-encodes text as a URL path segment, keeping only the unreserved ASCII characters.
static std::string encodeUrl(const std::string& text) {
    std::string out; char hex[4];

    for (const unsigned char c : text) {
        if (std::isalnum(c) || c == '-' || c == '_' || c == '.' || c == '~') out += static_cast<char>(c);

        else {
            std::snprintf(hex, sizeof(hex), "%%%02X", c); out += hex;
        }
    }

    return out;
}

/// Appends a Unicode code point of the basic multilingual plane to a string as UTF-8.
static void appendUtf8(std::string& out, unsigned code) {
    if (code < 0x80) out += static_cast<char>(code);

    else if (code < 0x800) {
        out += static_cast<char>(0xC0 | code >> 6); out += static_cast<char>(0x80 | (code & 0x3F));
    }

    else {
        out += static_cast<char>(0xE0 | code >> 12); out += static_cast<char>(0x80 | (code >> 6 & 0x3F));

        out += static_cast<char>(0x80 | (code & 0x3F));
    }
}

/// Extracts the compound names of a PubChem autocomplete response, decoding the JSON string escapes.
static std::vector<std::string> parseSuggestions(const std::string& json) {
    std::vector<std::string> names; size_t i = json.find("\"compound\"");

    if (i == std::string::npos || (i = json.find('[', i)) == std::string::npos) return names;

    while (++i < json.size() && json[i] != ']') {
        if (json[i] != '"') continue;

        std::string name;

        while (++i < json.size() && json[i] != '"') {
            if (json[i] != '\\' || ++i >= json.size()) name += json[i];

            else if (json[i] != 'u') name += json[i] == 'n' ? '\n' : json[i] == 't' ? '\t' : json[i];

            else if (i + 4 < json.size()) {
                appendUtf8(name, static_cast<unsigned>(std::strtoul(json.substr(i + 1, 4).c_str(), nullptr, 16))); i += 4;
            }
        }

        names.push_back(name);
    }

    return names;
}

/// Reads the atoms of the first record of a V2000 SDF file, returning an empty geometry when the record is malformed.
static Geometry parseSdf(const std::string& sdf) {
    std::istringstream in(sdf); std::string line, xyz; int natoms = 0;

    for (int i = 0; i < 4 && std::getline(in, line); ++i) natoms = std::atoi(line.substr(0, 3).c_str());

    for (int i = 0; i < natoms && std::getline(in, line); ++i) {
        std::istringstream atom(line); std::string x, y, z, symbol;

        atom >> x >> y >> z >> symbol; xyz += symbol + " " + x + " " + y + " " + z + "\n";
    }

    std::istringstream atoms(xyz);

    return natoms > 0 ? Geometry::load(atoms, natoms) : Geometry{};
}

/// Draws the search box with a dropdown of suggestions below it and loads the chosen compound into the viewer once it is downloaded.
void PubChemSearch::render(ViewerState& state) {
    if (structure && structure->done) {
        const bool loaded = load(state, *structure); open = open && !loaded; structure.reset();

        if (loaded) {
            query[0] = '\0'; highlight = -1;
        }
    }

    if (structure && ImGui::IsKeyPressed(ImGuiKey_Escape, false)) structure.reset();

    if (suggestion && suggestion->done) {
        if (suggestion->status < 0 && !offline_reported) state.last_error = kOffline;

        offline_reported = offline_reported || suggestion->status < 0;

        if (suggestion->status == 200) cache[suggestion->key] = parseSuggestions(suggestion->body);

        else edited = ImGui::GetTime() + kRetryDelay;

        suggestion.reset();
    }

    const ImGuiInputTextFlags flags = ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_EscapeClearsAll;

    const bool close = query[0] == '\0' && ImGui::IsKeyPressed(ImGuiKey_Escape);

    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 20.0f); ImGui::BeginDisabled(structure != nullptr);

    if (focus) ImGui::SetKeyboardFocusHere();

    focus = false;

    const bool enter = ImGui::InputTextWithHint("##PubChem", "Search PubChem by Name", query, sizeof(query), flags) && !structure;

    const bool active = ImGui::IsItemActive(), edited_now = ImGui::IsItemEdited(); ImGui::EndDisabled(); typing = active;

    const ImVec2 below(ImGui::GetItemRectMin().x, ImGui::GetItemRectMax().y + ImGui::GetStyle().ItemSpacing.y);

    const float width = ImGui::GetItemRectSize().x; const std::string key = query; const auto found = cache.find(key);

    if (edited_now) {
        edited = ImGui::GetTime(); highlight = -1;
    }

    const bool paused = ImGui::GetTime() - edited > kTypingPause, sent = suggestion && suggestion->key == key;

    if (found == cache.end() && key.size() >= kMinQuery && paused && !sent) {
        suggestion = start(state, key, kPubChem + "autocomplete/compound/" + encodeUrl(key) + "/json?limit=10");
    }

    const std::vector<std::string> names = found != cache.end() && key.size() >= kMinQuery ? found->second : std::vector<std::string>{};

    if (active && ImGui::IsKeyPressed(ImGuiKey_DownArrow)) highlight = std::min(highlight + 1, static_cast<int>(names.size()) - 1);

    if (active && ImGui::IsKeyPressed(ImGuiKey_UpArrow)) highlight = std::max(highlight - 1, -1);

    std::string chosen = enter ? (highlight >= 0 && highlight < static_cast<int>(names.size()) ? names[highlight] : key) : "";

    open = open && !close;

    if (structure || ((active || list_hovered) && key.size() >= kMinQuery)) {
        ImGui::SetNextWindowPos(below); ImGui::SetNextWindowSizeConstraints(ImVec2(width, 0.0f), ImVec2(width, FLT_MAX));

        ImGui::SetNextWindowBgAlpha(1.0f);

        ImGuiWindowFlags list_flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings;

        list_flags |= ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav;

        ImGui::Begin("##PubChemSuggestions", nullptr, list_flags);

        const ImVec2 corner = ImGui::GetWindowPos(), size = ImGui::GetWindowSize();

        ImGui::BringWindowToDisplayFront(ImGui::GetCurrentWindow());

        list_hovered = ImGui::IsMouseHoveringRect(corner, ImVec2(corner.x + size.x, corner.y + size.y), false);

        if (structure && structure->random) ImGui::TextDisabled("Loading a Random Compound from PubChem");

        else if (structure) ImGui::TextDisabled("Loading '%s' from PubChem", structure->key.c_str());

        else if (found == cache.end()) ImGui::TextDisabled("Searching PubChem");

        else if (names.empty()) ImGui::TextDisabled("No PubChem Matches");

        for (int i = 0; !structure && i < static_cast<int>(names.size()); ++i) {
            if (ImGui::Selectable(names[i].c_str(), i == highlight)) chosen = names[i];
        }

        ImGui::End();
    }

    else list_hovered = false;

    if (!chosen.empty()) structure = start(state, chosen, kPubChem + "pug/compound/name/" + encodeUrl(chosen) + "/SDF?record_type=3d");
}

/// Loads a finished random compound while the search is hidden, abandoning it on 'Esc' and abandoning any search download.
void PubChemSearch::finishRandom(ViewerState& state) {
    if (!structure || !structure->random || ImGui::IsKeyPressed(ImGuiKey_Escape, false)) {
        cancel(); return;
    }

    if (structure->done) {
        load(state, *structure); structure.reset();
    }
}

/// Starts downloading a PubChem URL on a detached thread through the HTTPS client of the zinq host.
std::shared_ptr<PubChemSearch::Download> PubChemSearch::start(const ViewerState& state, const std::string& key, const std::string& url) {
    auto download = std::make_shared<Download>(); download->key = key;

    if (!state.host || !state.host->fetch) {
        download->done = true; return download;
    }

    std::thread([download, host = *state.host, url]() {
        download->status = fetchUrl(host, url, download->body); download->done = true;
    }).detach();

    return download;
}

/// Downloads the 3D structure of a randomly drawn PubChem compound, which the next render loads into the viewer.
void PubChemSearch::surprise(const ViewerState& state) {
    structure = std::make_shared<Download>(); structure->random = true;

    if (!state.host || !state.host->fetch) {
        structure->done = true; return;
    }

    std::thread([download = structure, host = *state.host, seed = std::random_device{}()]() {
        std::mt19937 rng(seed); std::uniform_int_distribution<int> draw(1, kRandomCids); std::string title;

        for (int i = 0; i < kRandomTries && (i == 0 || download->status == 404); ++i) {
            const std::string cid = std::to_string(draw(rng)), url = kPubChem + "pug/compound/cid/" + cid;

            download->status = fetchUrl(host, url + "/SDF?record_type=3d", download->body); download->key = "CID " + cid;

            if (download->status == 200 && fetchUrl(host, url + "/property/Title/TXT", title) == 200) {
                title.erase(title.find_last_not_of(" \r\n") + 1); download->key = title.empty() ? download->key : title;
            }
        }

        download->done = true;
    }).detach();
}

/// Loads the 3D structure of a finished download into the viewer or reports why it is unavailable, returning whether it loaded.
bool PubChemSearch::load(ViewerState& state, const Download& download) {
    Geometry geom = download.status == 200 ? parseSdf(download.body) : Geometry{}; const bool loaded = !geom.getAtoms().empty();

    if (download.status < 0) state.last_error = kOffline;

    else if (download.status != 200 && download.status != 404) {
        const std::string status = std::to_string(download.status);

        state.last_error = "PubChem answered with the HTTP status " + status + ", so the search can be tried again later.";
    }

    else if (!loaded) state.last_error = "No 3D structure of '" + download.key + "' was found in PubChem.";

    else {
        state.openGeometry(std::move(geom), download.key); state.gui.notify("The molecule '" + download.key + "' was loaded from PubChem.");
    }

    return loaded;
}

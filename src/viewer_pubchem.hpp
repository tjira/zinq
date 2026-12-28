/// Declares the search and download of compounds from PubChem.
#pragma once

#include <atomic>
#include <map>
#include <memory>
#include <string>
#include <vector>

struct ViewerState;

/// Searches PubChem by compound name, suggesting names after a pause in typing and loading the 3D structure of the chosen compound.
class PubChemSearch {
public:
    /// Draws the search box with a dropdown of suggestions below it and loads the chosen compound into the viewer once it is downloaded.
    void render(ViewerState& state);

    /// Loads a finished random compound while the search is hidden, abandoning it on 'Esc' and abandoning any search download.
    void finishRandom(ViewerState& state);

    /// Abandons a running structure download, so that it cannot replace a molecule opened in the meantime.
    void cancel() { structure.reset(); typing = false; }

    /// Downloads the 3D structure of a randomly drawn PubChem compound, which the next render loads into the viewer.
    void surprise(const ViewerState& state);

    /// Returns whether a structure download is running, during which no other compound can be requested.
    bool isLoading() const { return structure != nullptr; }

    /// Opens the search over a loaded molecule and focuses its text box.
    void show() { open = true; focus = true; }

    /// Returns whether the search was opened over a loaded molecule and not yet closed.
    bool isOpen() const { return open; }

    /// Returns whether the search owns the Escape key, which then clears, cancels, or closes it instead of unwinding the editor.
    bool capturesEscape() const { return open || typing || structure; }

private:
    /// Response of a download running on a detached thread, tagged with its query or name, with a negative status when it failed.
    struct Download {
        std::string key, body; int status = -1; bool random = false; std::atomic<bool> done{false};
    };

    char query[128] = ""; double edited = 0.0; int highlight = -1;

    bool offline_reported = false, open = false, focus = false, list_hovered = false, typing = false;

    std::map<std::string, std::vector<std::string>> cache; std::shared_ptr<Download> suggestion, structure;

    /// Starts downloading a PubChem URL on a detached thread through the HTTPS client of the zinq host.
    static std::shared_ptr<Download> start(const ViewerState& state, const std::string& key, const std::string& url);

    /// Loads the 3D structure of a finished download into the viewer or reports why it is unavailable, returning whether it loaded.
    static bool load(ViewerState& state, const Download& download);
};

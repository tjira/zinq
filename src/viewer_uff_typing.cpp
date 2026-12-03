/// Implements UFF atom typing from the perceived bond orders, VSEPR steric numbers, and Hückel aromaticity of five- and six-rings.
#include "viewer_uff_typing.hpp"
#include "viewer_ptable.hpp"
#include "viewer_uff_params.hpp"

#include <algorithm>

/// Bonded neighbor of an atom with the index of the perceived link that connects them.
struct Edge {
    int atom; int link;
};

/// Atom adjacency with link indices, VSEPR steric numbers, lone pair donors to pi systems, and aromatic ring membership.
struct Topology {
    std::vector<std::vector<Edge>> edges; std::vector<int> steric; std::vector<char> donor; std::vector<char> aromatic;
};

/// Counts the VSEPR steric number from neighbors, open valences, and the lone pairs left after hypervalent bonding consumes them.
static int stericNumber(const AtomInfo& info, int degree, int order_sum) {
    if (info.valence == 0) return degree;

    const int open = std::max(0, info.valence - order_sum), excess = std::max(0, order_sum - info.valence);

    return degree + open + std::max(0, info.lone_pairs - (excess + 1) / 2);
}

/// Collects the link-indexed adjacency, the steric numbers, and the singly bonded lone pair atoms that can donate two pi electrons.
static Topology buildTopology(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence) {
    const size_t n = atoms.size(); Topology topo{ std::vector<std::vector<Edge>>(n), std::vector<int>(n), std::vector<char>(n), {} };

    for (int l = 0; l < static_cast<int>(valence.links.size()); ++l) {
        const Geometry::Valence::Link& link = valence.links[l];

        topo.edges[link.i].push_back({ link.j, l }); topo.edges[link.j].push_back({ link.i, l });
    }

    for (size_t a = 0; a < n; ++a) {
        const AtomInfo& info = get_atom_info(atoms[a].symbol); const int degree = static_cast<int>(topo.edges[a].size());

        topo.steric[a] = stericNumber(info, degree, valence.order_sum[a]);

        topo.donor[a] = info.lone_pairs > 0 && topo.steric[a] == 4 && degree <= 3 && valence.order_sum[a] == degree;
    }

    return topo;
}

/// Finds the smallest ring of at most six atoms closed by a link with a breadth-first search that skips the link, in cycle order.
static std::vector<int> smallestRing(const Topology& topo, int skip, int from, int to) {
    std::vector<int> parent(topo.edges.size(), -1), depth(topo.edges.size(), 0), queue = { from }; parent[from] = from;

    for (size_t q = 0; q < queue.size() && depth[queue[q]] <= 4; ++q) {
        const int u = queue[q];

        for (const Edge& e : topo.edges[u]) {
            if (e.link == skip || parent[e.atom] >= 0) continue;

            parent[e.atom] = u; depth[e.atom] = depth[u] + 1; queue.push_back(e.atom);

            if (e.atom != to) continue;

            std::vector<int> ring;

            for (int v = to; v != from; v = parent[v]) ring.push_back(v);

            ring.push_back(from); return ring;
        }
    }

    return {};
}

/// Counts the pi electrons an atom gives a ring, one from a double bond to a ring atom, two from a lone pair, or -1 breaking conjugation.
static int piElectrons(const Geometry::Valence& valence, const Topology& topo, const std::vector<char>& ring_atom, int a) {
    for (const Edge& e : topo.edges[a]) if (valence.links[e.link].order == 2 && ring_atom[e.atom]) return 1;

    return topo.donor[a] ? 2 : -1;
}

/// Marks the atoms of five- and six-membered rings holding six conjugated pi electrons and sets the bond orders inside them to 1.5.
static std::vector<char> perceiveAromatic(const Geometry::Valence& valence, const Topology& topo, std::vector<float>& orders) {
    std::vector<std::vector<int>> rings; std::vector<char> ring_atom(topo.edges.size(), 0), aromatic(topo.edges.size(), 0);

    for (int l = 0; l < static_cast<int>(valence.links.size()); ++l) {
        std::vector<int> ring = smallestRing(topo, l, valence.links[l].i, valence.links[l].j);

        if (ring.size() < 5) continue;

        for (int a : ring) ring_atom[a] = 1;

        rings.push_back(std::move(ring));
    }

    for (const std::vector<int>& ring : rings) {
        int electrons = 0;

        for (int a : ring) {
            const int pi = piElectrons(valence, topo, ring_atom, a); electrons = pi < 0 || electrons < 0 ? -1 : electrons + pi;
        }

        if (electrons != 6) continue;

        for (size_t k = 0; k < ring.size(); ++k) {
            const int a = ring[k], b = ring[(k + 1) % ring.size()]; aromatic[a] = 1;

            for (const Edge& e : topo.edges[a]) if (e.atom == b) orders[e.link] = 1.5f;
        }
    }

    return aromatic;
}

/// Picks the UFF type of an element without hybridization rules, preferring octahedral types above four neighbors and others below.
static int elementType(const std::string& symbol, int degree) {
    int first = -1;

    for (int t = 0; t < kUffTypeCount; ++t) {
        if (symbol != kUffTypes[t].symbol) continue;

        if (first < 0) first = t;

        if ((uffGeometry(kUffTypes[t]) == '6') == (degree > 4)) return t;
    }

    return first;
}

/// Types an atom from its element, steric number, aromaticity, lone pair conjugation, bridging, and bonded order sum.
static int typeOf(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence, const Topology& topo, int a) {
    const std::string& el = atoms[a].symbol; const std::vector<Edge>& edges = topo.edges[a]; const int steric = topo.steric[a];

    const auto planar = [&](const Edge& e) { return topo.steric[e.atom] == 3; };

    const bool conjugated = topo.donor[a] && std::any_of(edges.begin(), edges.end(), planar);

    const char hyb = topo.aromatic[a] || (el == "N" && conjugated) ? 'R' : steric <= 2 ? '1' : steric == 3 ? '2' : '3';

    if (el == "H") {
        const bool bridge = edges.size() == 2 && atoms[edges[0].atom].symbol == "B" && atoms[edges[1].atom].symbol == "B";

        return findUffType(bridge ? "H_b" : "H_");
    }

    if (el == "C" || el == "N" || el == "O") return findUffType(el + "_" + hyb);

    if (el == "B") return findUffType(steric <= 3 ? "B_2" : "B_3");

    if (el == "P") return findUffType(valence.order_sum[a] <= 3 ? "P_3+3" : "P_3+5");

    if (el == "S" && (hyb == 'R' || hyb == '2')) return findUffType(hyb == 'R' ? "S_R" : "S_2");

    if (el == "S") return findUffType(valence.order_sum[a] <= 2 ? "S_3+2" : valence.order_sum[a] <= 4 ? "S_3+4" : "S_3+6");

    return elementType(el, static_cast<int>(edges.size()));
}

/// Sets the UFF amide bond order 1.41 on single bonds between a resonant nitrogen and a carbonyl carbon.
static void markAmideBonds(const Geometry::Valence& valence, const Topology& topo, const std::vector<int>& types, std::vector<float>& orders) {
    const int c2 = findUffType("C_2"), nr = findUffType("N_R"), o2 = findUffType("O_2");

    const auto oxo = [&](const Edge& e) { return types[e.atom] == o2; };

    const auto carbonyl = [&](int c) { return types[c] == c2 && std::any_of(topo.edges[c].begin(), topo.edges[c].end(), oxo); };

    for (size_t l = 0; l < valence.links.size(); ++l) {
        const Geometry::Valence::Link& link = valence.links[l];

        if (link.order != 1) continue;

        if ((types[link.i] == nr && carbonyl(link.j)) || (types[link.j] == nr && carbonyl(link.i))) orders[l] = 1.41f;
    }
}

/// Assigns UFF atom types from element, steric number, conjugation, and aromatic ring membership, together with the UFF bond orders.
UffTyping assignUffTypes(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence) {
    Topology topo = buildTopology(atoms, valence); std::vector<float> orders(valence.links.size());

    for (size_t l = 0; l < valence.links.size(); ++l) orders[l] = static_cast<float>(std::max(1, valence.links[l].order));

    topo.aromatic = perceiveAromatic(valence, topo, orders);

    UffTyping typing{ std::vector<int>(atoms.size()), std::vector<std::vector<UffBond>>(atoms.size()) };

    for (int a = 0; a < static_cast<int>(atoms.size()); ++a) typing.types[a] = typeOf(atoms, valence, topo, a);

    markAmideBonds(valence, topo, typing.types, orders);

    for (size_t a = 0; a < atoms.size(); ++a) for (const Edge& e : topo.edges[a]) typing.bonds[a].push_back({ e.atom, orders[e.link] });

    return typing;
}

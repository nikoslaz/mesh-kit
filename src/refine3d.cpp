#include "refine3d.hpp"
#include "delaunay3d.hpp"
#include "geometry.hpp"
#include "quality.hpp"
#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <utility>

// In a ghost mesh, point 0 is the vertex at infinity (see delaunay3d.cpp).

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

static Point3 midpoint(const Point3& a, const Point3& b) {
    return {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
}

// Circumcentre of triangle abc (lies in its plane).
static Point3 triCircumcenter(const Point3& a, const Point3& b, const Point3& c) {
    Point3 u = sub(b, a), v = sub(c, a);
    Point3 n = cross(u, v);
    double uu = dot(u, u), vv = dot(v, v), nn = dot(n, n);
    Point3 w{uu * v.x - vv * u.x, uu * v.y - vv * u.y, uu * v.z - vv * u.z};
    Point3 o = cross(w, n);
    return {a.x + o.x / (2 * nn), a.y + o.y / (2 * nn), a.z + o.z / (2 * nn)};
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

struct HullFace {
    std::array<int,3> v;
    int apex;        // 4th vertex of the real tet behind the face
    Point3 centre;   // centre and squared radius of the smallest sphere through the 3 vertices
    double r2;
};

struct Boundary {
    std::vector<HullFace> faces;                 // hull triangles (rebuilt after each boundary insertion)
    std::vector<std::pair<int,int>> segments;    // the domain's edges, split as refinement goes on
    std::map<std::pair<int,int>, int> segmentIndex;   // (min, max) vertex pair -> index in segments
};

static std::pair<int,int> edgeKey(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

static void addSegment(Boundary& bd, int a, int b) {
    bd.segmentIndex[edgeKey(a, b)] = static_cast<int>(bd.segments.size());
    bd.segments.push_back({a, b});
}

static std::array<int,3> realFace(const Tet& ghost) {   // the 3 real vertices of a ghost tet
    int vs[4] = {ghost.v0, ghost.v1, ghost.v2, ghost.v3};
    std::array<int,3> f;
    int k = 0;
    for (int v : vs) if (v != 0) f[k++] = v;
    return f;
}

// Hull triangles are the real faces of the ghost tets.
static void findHullFaces(const TetMesh& mesh, Boundary& bd) {
    bd.faces.clear();
    const auto& P = mesh.points;
    for (const Tet& t : mesh.tets) {
        if (!isGhost(t)) continue;
        int vs[4] = {t.v0, t.v1, t.v2, t.v3};
        int ns[4] = {t.n0, t.n1, t.n2, t.n3};
        HullFace h;
        h.v = realFace(t);
        h.apex = -1;
        for (int i = 0; i < 4; i++) {
            if (vs[i] != 0) continue;
            const Tet& r = mesh.tets[ns[i]];   // the real tet across the hull face
            int rv[4] = {r.v0, r.v1, r.v2, r.v3};
            for (int v : rv) if (v != h.v[0] && v != h.v[1] && v != h.v[2]) h.apex = v;
        }
        h.centre = triCircumcenter(P[h.v[0]], P[h.v[1]], P[h.v[2]]);
        Point3 r = sub(P[h.v[0]], h.centre);
        h.r2 = dot(r, r);
        bd.faces.push_back(h);
    }
}

// Segments: hull edges where the two hull triangles on them are not coplanar. Found once, at the start;
// later they only change by being split, so we split them in the list too.
static void findSegments(const TetMesh& mesh, Boundary& bd) {
    std::map<std::pair<int,int>, std::vector<int>> apexes;   // hull edge -> third vertex of each hull triangle on it
    for (const HullFace& h : bd.faces) {
        for (int i = 0; i < 3; i++) {
            int a = h.v[i], b = h.v[(i + 1) % 3];
            apexes[{std::min(a, b), std::max(a, b)}].push_back(h.v[(i + 2) % 3]);
        }
    }
    const auto& P = mesh.points;
    bd.segments.clear();
    bd.segmentIndex.clear();
    for (const auto& [e, ap] : apexes) {
        if (ap.size() != 2) continue;   // cannot happen on a closed hull
        if (orientation(P[e.first], P[e.second], P[ap[0]], P[ap[1]]) != 0) addSegment(bd, e.first, e.second);
    }
}

// p is strictly inside the diametral sphere of segment ab
static bool encroachesSegment(const Point3& a, const Point3& b, const Point3& p) {
    return dot(sub(a, p), sub(b, p)) < 0;
}

static bool encroachesFace(const HullFace& h, const Point3& p) {
    Point3 d = sub(p, h.centre);
    return dot(d, d) < h.r2;
}

static int encroachedSegment(const TetMesh& mesh, const Boundary& bd, const Point3& p) {
    for (std::size_t i = 0; i < bd.segments.size(); i++) {
        const auto& s = bd.segments[i];
        if (encroachesSegment(mesh.points[s.first], mesh.points[s.second], p)) return static_cast<int>(i);
    }
    return -1;
}

static int encroachedFace(const Boundary& bd, const Point3& p) {
    for (std::size_t i = 0; i < bd.faces.size(); i++)
        if (encroachesFace(bd.faces[i], p)) return static_cast<int>(i);
    return -1;
}

static int findSegment(const Boundary& bd, int a, int b) {
    auto it = bd.segmentIndex.find(edgeKey(a, b));
    return it == bd.segmentIndex.end() ? -1 : it->second;
}

static bool sameTet(const Tet& a, const Tet& b) {
    return a.v0 == b.v0 && a.v1 == b.v1 && a.v2 == b.v2 && a.v3 == b.v3;
}

// true if p is already a vertex of the tet that contains it (insertPoint3d would add nothing)
static bool isDuplicate(const TetMesh& mesh, int t, const Point3& p) {
    const Tet& k = mesh.tets[t];
    int vs[4] = {k.v0, k.v1, k.v2, k.v3};
    for (int v : vs) {
        if (v == 0) continue;
        const Point3& q = mesh.points[v];
        if (q.x == p.x && q.y == p.y && q.z == p.z) return true;
    }
    return false;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

struct Split {
    Point3 p;
    bool onBoundary = true;
    int segment = -1;   // index in bd.segments if p splits a segment
};

static Split splitSegment(const TetMesh& mesh, const Boundary& bd, int s) {
    return {midpoint(mesh.points[bd.segments[s].first], mesh.points[bd.segments[s].second]), true, s};
}

// Split hull triangle f at its circumcentre, unless that point encroaches a segment (split the segment).
static Split splitFace(const TetMesh& mesh, const Boundary& bd, const std::array<int,3>& f) {
    const auto& P = mesh.points;
    const Point3 &a = P[f[0]], &b = P[f[1]], &d = P[f[2]];
    Point3 fc = triCircumcenter(a, b, d);

    int s = encroachedSegment(mesh, bd, fc);
    if (s != -1) return splitSegment(mesh, bd, s);

    int k = locateTet3d(mesh, fc);
    if (k != -1 && !isGhost(mesh.tets[k])) return {fc, true, -1};

    // fc is outside the hull (round-off, or an obtuse triangle next to a non-segment edge):
    // split the triangle's longest edge, which lies on the hull
    double ab = dot(sub(a, b), sub(a, b)), bdl = dot(sub(b, d), sub(b, d)), da = dot(sub(d, a), sub(d, a));
    int e0 = f[2], e1 = f[0];
    if (ab >= bdl && ab >= da) { e0 = f[0]; e1 = f[1]; }
    else if (bdl >= da)        { e0 = f[1]; e1 = f[2]; }
    return {midpoint(P[e0], P[e1]), true, findSegment(bd, e0, e1)};
}

// The point that splits bad tet t, after the boundary rules.
static Split splitTet(const TetMesh& mesh, const Boundary& bd, const Tet& t) {
    const auto& P = mesh.points;
    Point3 c = circumcenter(P[t.v0], P[t.v1], P[t.v2], P[t.v3]);

    // 1. c encroaches a segment -> split the segment
    int s = encroachedSegment(mesh, bd, c);
    if (s != -1) return splitSegment(mesh, bd, s);

    // 2. c encroaches a hull triangle -> split it
    int fi = encroachedFace(bd, c);
    if (fi != -1) return splitFace(mesh, bd, bd.faces[fi].v);

    // 3. c outside the hull (cannot happen once nothing is encroached; kept for round-off) -> split the hull triangle it sees
    int k = locateTet3d(mesh, c);
    if (k != -1 && isGhost(mesh.tets[k])) return splitFace(mesh, bd, realFace(mesh.tets[k]));

    return {c, false, -1};   // 4. inside, encroaches nothing: insert c
}

// The boundary element that an existing vertex encroaches, split. Only the vertices next to each hull
// triangle are checked: its own and the apex of the tet behind it. nullopt if nothing is encroached.
static std::optional<Split> encroachedBoundary(const TetMesh& mesh, const Boundary& bd) {
    const auto& P = mesh.points;
    for (const HullFace& h : bd.faces) {
        for (int i = 0; i < 3; i++) {
            int s = findSegment(bd, h.v[i], h.v[(i + 1) % 3]);
            if (s == -1) continue;
            const Point3 &a = P[h.v[i]], &b = P[h.v[(i + 1) % 3]];
            if (encroachesSegment(a, b, P[h.v[(i + 2) % 3]]) || encroachesSegment(a, b, P[h.apex]))
                return splitSegment(mesh, bd, s);
        }
    }
    for (const HullFace& h : bd.faces) {
        if (encroachesFace(h, P[h.apex])) return splitFace(mesh, bd, h.v);
    }
    return std::nullopt;
}

// Inserts sp and keeps bd up to date. false if nothing was inserted.
static bool apply(TetMesh& mesh, Boundary& bd, const Split& sp) {
    int k = locateTet3d(mesh, sp.p);
    if (k == -1 || isDuplicate(mesh, k, sp.p)) return false;
    int idx = insertPoint3d(mesh, sp.p);
    if (idx == -1) return false;

    if (sp.segment != -1) {   // (a, b) -> (a, idx) and (idx, b)
        auto [a, b] = bd.segments[sp.segment];
        bd.segmentIndex.erase(edgeKey(a, b));
        bd.segments[sp.segment].second = idx;
        bd.segmentIndex[edgeKey(a, idx)] = sp.segment;
        addSegment(bd, idx, b);
    }
    if (sp.onBoundary) findHullFaces(mesh, bd);   // interior points never change the hull
    return true;
}

int refine3d(TetMesh& mesh, double maxRatio, int maxPoints) {
    Boundary bd;
    findHullFaces(mesh, bd);
    findSegments(mesh, bd);
    int inserted = 0;

    // splits every encroached segment and hull triangle (they come first, as in Ruppert's 2D algorithm)
    auto fixBoundary = [&]() {
        while (inserted < maxPoints) {
            std::optional<Split> sp = encroachedBoundary(mesh, bd);
            if (!sp || !apply(mesh, bd, *sp)) return;
            inserted++;
        }
    };

    fixBoundary();
    while (inserted < maxPoints) {
        // the bad tets of this pass (a copy: insertions reuse tet slots)
        std::vector<std::pair<int, Tet>> bad;
        for (std::size_t i = 0; i < mesh.tets.size(); i++) {
            const Tet& t = mesh.tets[i];
            if (isGhost(t)) continue;
            const auto& P = mesh.points;
            if (tetRadiusEdgeRatio(P[t.v0], P[t.v1], P[t.v2], P[t.v3]) > maxRatio)
                bad.push_back({static_cast<int>(i), t});
        }
        if (bad.empty()) break;

        int before = inserted;
        for (const auto& [i, t] : bad) {
            if (inserted >= maxPoints) break;
            if (i >= static_cast<int>(mesh.tets.size()) || !sameTet(mesh.tets[i], t)) continue;   // already gone

            Split sp = splitTet(mesh, bd, t);
            if (!apply(mesh, bd, sp)) continue;
            inserted++;
            if (sp.onBoundary) fixBoundary();
        }
        if (inserted == before) break;   // no progress
    }
    return inserted;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

TetMesh refinedDelaunay3d(const std::vector<Point3>& points, double maxRatio, int maxPoints) {
    std::vector<int> seq;
    TetMesh ghost = buildGhostMesh(points, seq);

    TetMesh result;
    result.points = points;
    if (seq.empty()) return result;   // empty or coplanar input: no tets

    refine3d(ghost, maxRatio, maxPoints);
    TetMesh s = stripGhosts(ghost);

    // stripped vertex v < n is input point seq[v]; new points keep their place after the input
    const int n = static_cast<int>(seq.size());
    for (std::size_t v = n; v < s.points.size(); v++) result.points.push_back(s.points[v]);
    result.tets = s.tets;
    auto remap = [&](int v) { return v < n ? seq[v] : v; };
    for (auto& t : result.tets) {
        t.v0 = remap(t.v0);
        t.v1 = remap(t.v1);
        t.v2 = remap(t.v2);
        t.v3 = remap(t.v3);
    }
    result.lastTet = 0;
    return result;
}

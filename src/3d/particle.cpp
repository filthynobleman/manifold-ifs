/**
 * @file        particle.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#include <ifs/3d/particle.hpp>

#include <ifs/utils/utils.hpp>

#include <algorithm>
#include <cmath>
#include <limits>


namespace
{

// Projects barycentric coordinates back onto the simplex after floating point drift
inline void Sanitize(Eigen::Vector3d& p)
{
    p = p.cwiseMax(0.0);
    double s = p.sum();
    if (s > 0.0 && std::isfinite(s))
        p /= s;
    else
        p.setConstant(1.0 / 3.0);
}

} // anonymous namespace


const char* ifs::ToString(MoveStatus Status)
{
    switch (Status)
    {
    case MoveStatus::OK:         return "ok";
    case MoveStatus::BOUNDARY:   return "boundary";
    case MoveStatus::STUCK:      return "stuck";
    case MoveStatus::DEGENERATE: return "degenerate";
    case MoveStatus::ITER_LIMIT: return "iteration limit";
    }
    return "unknown";
}


ifs::Particle::Particle(int TriIdx,
                        const ifs::Mesh& M)
    : m_Tri(TriIdx), m_Pos(Eigen::Vector3d::Constant(1.0 / 3.0))
{ }

ifs::Particle::Particle(int TriIdx,
                        const Eigen::Vector3d &Bary)
    : m_Tri(TriIdx), m_Pos(Bary)
{
    Sanitize(m_Pos);
}


ifs::MoveStatus ifs::Particle::Move(double Distance,
                                    const ifs::ExpMapUV& Map)
{
    return Walk(Eigen::Vector2d::Zero(), Distance, true, Map);
}

ifs::MoveStatus ifs::Particle::Move(const Eigen::Vector2d &Dir,
                                    double Distance,
                                    const ifs::ExpMapUV &Map)
{
    double n = Dir.norm();
    if (!(n > 0.0) || !std::isfinite(n))
        return MoveStatus::DEGENERATE;
    return Walk(Dir / n, Distance, false, Map);
}


void ifs::Particle::CrossEdge(int e, const ifs::Mesh &M)
{
    const int Next = M.TriTriAdj(m_Tri, e);
    const int ee = M.EdgeCross(m_Tri, e);
    const double pa = m_Pos[(e + 1) % 3];
    const double pb = m_Pos[(e + 2) % 3];
    Eigen::Vector3d NewPos;
    NewPos[ee] = 0.0;
    if (M.EdgeSameDirection(m_Tri, e))
    {
        // Inconsistent orientation: the shared edge keeps its direction
        NewPos[(ee + 1) % 3] = pa;
        NewPos[(ee + 2) % 3] = pb;
    }
    else
    {
        // Coherent orientation: the shared edge is traversed backward
        NewPos[(ee + 1) % 3] = pb;
        NewPos[(ee + 2) % 3] = pa;
    }
    m_Pos = NewPos;
    Sanitize(m_Pos);
    m_Tri = Next;
}


ifs::MoveStatus ifs::Particle::Walk(const Eigen::Vector2d &Dir,
                                    double Distance,
                                    bool Radial,
                                    const ifs::ExpMapUV &Map)
{
    if (!(Distance > 0.0) || !std::isfinite(Distance))
        return MoveStatus::OK;

    const ifs::Mesh& M = Map.GetMesh();
    // Generous cap: a geodesic never crosses the same triangle many times
    const long long MaxSteps = 4LL * M.NumTriangles() + 1024;

    double Remaining = Distance;
    int EnteredEdge = -1;
    int ZeroSteps = 0;
    // Set after a bounce: follow the 3D distance field in the current triangle
    bool Force3D = false;
    // Set after a second bounce: descent lines converge onto an edge, slide along it
    bool Slide = false;
    int SlideEdge = -1;

    for (long long Step = 0; Step < MaxSteps; ++Step)
    {
        const int t = m_Tri;

        // Unit direction of movement in this triangle, as a barycentric velocity
        Eigen::Vector3d Vel = Eigen::Vector3d::Zero();
        Eigen::Vector2d DirUV = Dir;
        if (Radial)
        {
            Eigen::Vector2d uv = Map.GetUV(t, m_Pos);
            double n = uv.norm();
            // Already at the center of the map
            if (!(n > 1e-14 * M.EdgeLength(t, 0)))
                return MoveStatus::OK;
            DirUV = -uv / n;
        }

        // Straight lines in log coordinates are geodesics on the surface. Folded
        // triangles still map fixed directions consistently with their neighbors
        // (shared vertices have the same coordinates), but not radial ones.
        const bool UseUV = !Force3D &&
                           (Map.IsValid(t) || (!Radial && Map.UVToBary(t).squaredNorm() > 0.0));
        if (Slide)
        {
            // Move along the edge toward the endpoint with lower (radial) or
            // higher (outward fixed direction) distance
            const int ia = (SlideEdge + 1) % 3;
            const int ib = (SlideEdge + 2) % 3;
            const double Da = Map.GetDistance(M.Triangles(t, ia));
            const double Db = Map.GetDistance(M.Triangles(t, ib));
            if (Da == Db)
                return MoveStatus::STUCK;
            bool Descend = true;
            if (!Radial)
                Descend = DirUV.dot(Map.GetUV(t, m_Pos)) < 0.0;
            const int To = ((Db < Da) == Descend) ? ib : ia;
            const int From = To == ib ? ia : ib;
            const double Len = M.EdgeLength(t, SlideEdge);
            if (!(Len > 0.0))
                return MoveStatus::DEGENERATE;
            Vel[To] = 1.0 / Len;
            Vel[From] = -1.0 / Len;
        }
        else if (UseUV)
        {
            Vel = Map.UVToBary(t) * DirUV;
        }
        else
        {
            // The log map folds here (cut locus or source neighborhood): follow the
            // distance field directly on the 3D triangle instead.
            Eigen::Vector3d g = Map.GetGrad3D(t);
            double gn = g.norm();
            if (gn > 0.0 && std::isfinite(gn))
            {
                double Sign = -1.0;
                if (!Radial)
                {
                    // Keep the radial component of the requested direction
                    Eigen::Vector2d uv = Map.GetUV(t, m_Pos);
                    Sign = DirUV.dot(uv) >= 0.0 ? 1.0 : -1.0;
                }
                Vel = M.BaryGradient(t) * (Sign * g / gn);
            }
        }
        // Barycentric velocities must sum to zero
        Vel.array() -= Vel.sum() / 3.0;

        // Find the edge with the closest intersection: Pos + s * Vel has a zero entry
        const double VelScale = Vel.cwiseAbs().maxCoeff();
        if (!(VelScale > 0.0) || !std::isfinite(VelScale))
            return MoveStatus::DEGENERATE;
        int e = -1;
        double s = std::numeric_limits<double>::infinity();
        for (int j = 0; j < 3; ++j)
        {
            if (Vel[j] >= -1e-12 * VelScale)
                continue;
            double sj = std::max(0.0, m_Pos[j]) / -Vel[j];
            if (sj < s)
            {
                s = sj;
                e = j;
            }
        }
        if (e < 0)
            return MoveStatus::DEGENERATE;

        // The movement ends inside this triangle
        if (Remaining <= s)
        {
            m_Pos += Remaining * Vel;
            Sanitize(m_Pos);
            return MoveStatus::OK;
        }

        // Zero-length steps are legitimate when walking around a vertex, but
        // bouncing back through the edge we just entered means that the direction
        // field folds onto itself. Retry once along the 3D distance field, then stop
        // on the fold instead of looping forever.
        const bool Zero = s <= 1e-12 * M.EdgeLength(t, e);
        if (Zero && e == EnteredEdge)
        {
            if (!Force3D && Map.GetGrad3D(t).squaredNorm() > 0.0)
            {
                Force3D = true;
                continue;
            }
            if (!Slide)
            {
                Slide = true;
                SlideEdge = e;
                continue;
            }
            return MoveStatus::STUCK;
        }

        // Move onto the edge
        m_Pos += s * Vel;
        m_Pos[e] = 0.0;
        Sanitize(m_Pos);
        Remaining -= s;

        if (Zero)
        {
            if (++ZeroSteps > 64)
                return MoveStatus::STUCK;
        }
        else
        {
            ZeroSteps = 0;
            Force3D = false;
            Slide = false;
        }

        // Boundary (or non-manifold) edge: stay on it
        if (M.TriTriAdj(t, e) < 0)
            return MoveStatus::BOUNDARY;

        // Slide edges are local to the triangle being left
        Slide = false;
        EnteredEdge = M.EdgeCross(t, e);
        CrossEdge(e, M);
    }

    return MoveStatus::ITER_LIMIT;
}

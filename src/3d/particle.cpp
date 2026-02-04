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


ifs::Particle::Particle(int TriIdx, 
                        const Eigen::Vector2d &Baryc, 
                        const std::vector<Eigen::Vector2d> &Directions)
{
    m_Tri = TriIdx;
    m_Pos = Baryc;
    m_Dirs = Directions;
}

ifs::Particle::Particle(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
    m_Dirs = P.m_Dirs;
}
ifs::Particle::Particle(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
    m_Dirs = std::move(P.m_Dirs);
}
ifs::Particle& ifs::Particle::operator=(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
    m_Dirs = P.m_Dirs;
    return *this;
}
ifs::Particle& ifs::Particle::operator=(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
    m_Dirs = std::move(P.m_Dirs);
    return *this;
}

ifs::Particle::~Particle() { }

int ifs::Particle::GetTriangle() const { return m_Tri; }
int ifs::Particle::NumDirections() const { return m_Dirs.size(); }
const Eigen::Vector2d &ifs::Particle::Direction(int i) const { return m_Dirs[i]; }
const Eigen::Vector2d &ifs::Particle::Position() const { return m_Pos; }
Eigen::Vector3d ifs::Particle::Position3D(const ifs::Mesh &M) const
{
    Eigen::Vector3d Pos2D;
    Pos2D.segment<2>(0) = m_Pos;
    Pos2D[2] = 1.0;
    return M.Jacobian(m_Tri) * Pos2D;
}

void ifs::Particle::Move(int Dir, 
                         double Distance, 
                         const ifs::Mesh &M)
{
    while (Distance > 0.0)
        Distance -= MoveUntilEdge(Direction(Dir), Distance, M);
}

double ifs::Particle::MoveUntilEdge(const Eigen::Vector2d &Dir, 
                                    double Distance, 
                                    const ifs::Mesh &M)
{
    // How much should I move in 2D to match 3D distance?
    Eigen::Vector3d Dir3D{ Dir.x(), Dir.y(), 0.0 };
    Dir3D = (M.Jacobian(m_Tri) * Dir3D).eval();
    // A 2D unit has this length in 3D
    double D23Fac = Dir3D.norm();
    // How much distance in 2D?
    double Dist2D = Distance / D23Fac;

    // Find intersection to edges
    // Edge 0 is the diagonal. It is crossed when X = -Y + 1
    // Pos.x + t * Dir.x = 1 - Pos.y - t * Dir.y
    // t * (Dir.x + Dir.y) = 1 - Pos.y - Pos.x
    double t0 = (1 - m_Pos.sum()) / Dir.sum();

    // Edge 1 is the Y axis. It is crossed when X = 0
    // Pos.x + t * Dir.x = 0
    double t1 = - m_Pos.x() / Dir.x();

    // Edge 2 is the X axis. It is crossed when Y = 0
    // Pos.y + t * Dir.y = 0
    double t2 = - m_Pos.y() / Dir.y();

    // Who's the crossed edge?
    int e = 2;
    double d = t2;
    if (t0 >= 1e-6)
    {
        if ((t1 < 1e-6 || t0 <= t1) && (t2 < 1e-6 || t0 <= t2))
        {
            e = 0;
            d = t0;
        }
    }
    if (t1 >= 1e-6)
    {
        if ((t0 < 1e-6 || t1 <= t0) && (t2 < 1e-6 || t1 <= t2))
        {
            e = 1;
            d = t1;
        }
    }

    // Final position
    m_Pos += std::min(d, Dist2D) * Dir;

    // Clamp inside triangle (with margin)
    m_Pos.x() = std::min(1.0 - 1e-3, std::max(1e-3, m_Pos.x()));
    m_Pos.y() = std::min(1 - 1e-3 - m_Pos.x(), std::max(1e-3, m_Pos.y()));
    
    // If no edge has been reached, stop here
    if (Dist2D < d)
        return Distance;

    // Get crossing point
    double s = m_Pos.x();
    if (e == 1)
        s = 1.0 - m_Pos.y();
    else if (e == 0)
        s = (m_Pos - Eigen::Vector2d{ 1.0, 0.0 }).norm() / std::sqrt(2.0);
    
    // Get next position
    switch (M.EdgeCross(m_Tri, e))
    {
    case 0:
        m_Pos.x() = s;
        m_Pos.y() = 1 - s;
        break;
    case 1:
        m_Pos.x() = 0;
        m_Pos.y() = s;
        break;
    // case 2:
    default:
        m_Pos.x() = 1 - s;
        m_Pos.y() = 0;
        break;
    }

    // Clamp inside the triangle to avoid crossing again the same edge
    m_Pos.x() = std::min(1.0 - 1e-3, std::max(1e-3, m_Pos.x()));
    m_Pos.y() = std::min(1.0 - 1e-3 - m_Pos.x(), std::max(1e-3, m_Pos.y()));

    // Compute local bases
    int v1 = (e + 1) % 3;
    int v2 = (e + 2) % 3;
    Eigen::Vector3d E1 = (M.Vertex(v2) - M.Vertex(v1)).eval().normalized();
    Eigen::Vector3d E2 = -E1;
    Eigen::Vector3d B1 = M.Normal(m_Tri).cross(E1).normalized();
    Eigen::Vector3d B2 = M.Normal(M.TriTriAdj(m_Tri, e)).cross(E2).normalized();

    for (int i = 0; i < NumDirections(); ++i)
    {
        Dir3D.segment<2>(0) = m_Dirs[i];
        Dir3D[2] = 0.0;
        Dir3D = (M.Jacobian(m_Tri) * Dir3D).eval();
        m_Dirs[i].x() = Dir3D.dot(E1);
        m_Dirs[i].y() = Dir3D.dot(B1);
        Dir3D = - m_Dirs[i].x() * E2 - m_Dirs[i].y() * B2;
        m_Dirs[i] = (M.InvJacobian(M.TriTriAdj(m_Tri, e)) * Dir3D).eval().segment<2>(0);
    }

    // Next triangle
    m_Tri = M.TriTriAdj(m_Tri, e);

    // How much distance has been covered in 3D?
    return D23Fac * d;
}
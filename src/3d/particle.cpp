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
                        const ifs::Mesh& M)
{
    m_Tri = TriIdx;
    m_Pos = Eigen::Vector3d{ 1.0, 1.0, 1.0 } / 3.0;
    m_LRF = M.LocalReferenceFrame(m_Tri);
}

ifs::Particle::Particle(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
    m_LRF = P.m_LRF;
}
ifs::Particle::Particle(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
    m_LRF = std::move(P.m_LRF);
}
ifs::Particle& ifs::Particle::operator=(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
    m_LRF = P.m_LRF;
    return *this;
}
ifs::Particle& ifs::Particle::operator=(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
    m_LRF = std::move(P.m_LRF);
    return *this;
}

ifs::Particle::~Particle() { }

int ifs::Particle::GetTriangle() const { return m_Tri; }
const Eigen::Matrix3d &ifs::Particle::LocalReferenceFrame() const { return m_LRF; }
const Eigen::Vector3d &ifs::Particle::Position() const { return m_Pos; }
Eigen::Vector3d ifs::Particle::Position3D(const ifs::Mesh &M) const
{
    return M.Jacobian(m_Tri) * m_Pos;
}

void ifs::Particle::Move(const Eigen::Vector3d& Dir, 
                         double Distance, 
                         const ifs::Mesh &M)
{
    while (Distance > 0.0)
        Distance -= MoveUntilEdge(Dir, Distance, M);
}

#include <iostream>

double ifs::Particle::MoveUntilEdge(const Eigen::Vector3d &Dir, 
                                    double Distance, 
                                    const ifs::Mesh &M)
{
    // Find intersection to edges
    // Easier with barycentric coordinates
    Eigen::Vector3d BDir = M.InvJacobian(m_Tri) * (m_LRF * Dir).stableNormalized();
    // BDir.stableNormalize();
    Eigen::Vector3d t = -m_Pos.cwiseQuotient(BDir);

    // Who's the crossed edge?
    int e = -1;
    double d = std::numeric_limits<double>::infinity();
    for (int j = 0; j < 3; ++j)
    {
        if (t[j] <= -1e-12)
            continue;
        if (t[j] > d)
            continue;
        if (BDir[j] >= 0)
            continue;
        e = j;
        d = std::abs(t[j]);
    }
    if (e < 0)
    {
        // for (int j = 0; j < 3; ++j)
        // {
        //     if (std::abs(t[j]) <= 1e-12)
        //         continue;
        //     if (std::abs(t[j]) > d && d >= 1e-12)
        //         continue;
        //     e = j;
        //     d = t[j];
        // }
        std::cerr << m_Pos.transpose() << std::endl;
        std::cerr << BDir.transpose() << std::endl;
        std::cerr << t.transpose() << std::endl;
        exit(EXIT_FAILURE);
    }

    // How much is that distance in 3D?
    // Remember || Dir || = 1, meaning || J * BDir || = 1
    // Dist3D   = || J * (m_Pos + d * BDir) - J * m_Pos || =
    //          = || d * J * BDir || = d * || J * BDir || = d
    double Dist3D = d; //(M.Jacobian(m_Tri) * d * BDir).eval().norm();


    // if (d < 1e-4)
    //     return Distance;

    // We end up inside the triangle? (allow for some threshold)
    if (Distance < Dist3D - 1e-3)
    {
        m_Pos += Distance * BDir;
        return Distance;
    }


    // Final position
    m_Pos += d * BDir;

    // Clamp exactly on the edge
    m_Pos[e] = 0;
    m_Pos /= m_Pos.sum();

    // Change coordinates according to the next triangle
    // Remember that the opposite edge has coordinate 0, but the other
    // two vertices are traversed in inverted order
    Eigen::Vector3d NewPos;
    int ee = -1;
    for (ee = 0; ee < 3; ++ee)
    {
        if (M.TriTriAdj(M.TriTriAdj(m_Tri, e), ee) == m_Tri)
            break;
    }
    NewPos[ee] = 0;
    NewPos[(ee + 1) % 3] = m_Pos[(e + 2) % 3];
    NewPos[(ee + 2) % 3] = m_Pos[(e + 1) % 3];
    m_Pos = NewPos;

    // Compute local bases
    int v1 = M.Triangles(m_Tri, (e + 1) % 3);
    int v2 = M.Triangles(m_Tri, (e + 2) % 3);
    int v3 = M.Triangles(m_Tri, e);
    int v4 = M.Triangles(M.TriTriAdj(m_Tri, e), ee);
    Eigen::Vector3d E1 = (M.Vertex(v2) - M.Vertex(v1)).eval().stableNormalized();
    Eigen::Vector3d E2 = -E1;
    Eigen::Vector3d B1 = M.Normal(m_Tri).cross(E1).stableNormalized();
    Eigen::Vector3d B2 = M.Normal(M.TriTriAdj(m_Tri, e)).cross(E2).stableNormalized();
    // // This one is more robust if triangles are not oriented coherently
    // // Though, it's probably less robust if triangles are bad
    // Eigen::Vector3d B1 = (M.Vertex(v3) - M.Vertex(v1)).eval();
    // B1 = (B1 - B1.dot(E1) * E1).eval().stableNormalized();
    // Eigen::Vector3d B2 = (M.Vertex(v4) - M.Vertex(v1)).eval();
    // B2 = (B2 - B2.dot(E2) * E2).eval().stableNormalized();

    // Parallel transport of local reference frame
    for (int i = 0; i < 2; ++i)
    {
        double alpha = m_LRF.col(i).dot(E1);
        double beta = m_LRF.col(i).dot(B1);
        m_LRF.col(i) = - alpha * E2 - beta * B2;
    }
    m_LRF.col(2) = M.Normal(M.TriTriAdj(m_Tri, e));

    // Next triangle
    m_Tri = M.TriTriAdj(m_Tri, e);

    // How much distance has been covered in 3D?
    return Dist3D;
}
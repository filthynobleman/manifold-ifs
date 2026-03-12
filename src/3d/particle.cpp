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

#include <igl/barycentric_coordinates.h>


ifs::Particle::Particle(int TriIdx, 
                        const ifs::Mesh& M)
{
    m_Tri = TriIdx;
    m_Pos = Eigen::Vector3d{ 1.0, 1.0, 1.0 } / 3.0;
}

ifs::Particle::Particle(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
}
ifs::Particle::Particle(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
}
ifs::Particle& ifs::Particle::operator=(const ifs::Particle &P)
{
    m_Tri = P.m_Tri;
    m_Pos = P.m_Pos;
    return *this;
}
ifs::Particle& ifs::Particle::operator=(ifs::Particle &&P)
{
    m_Tri = std::move(P.m_Tri);
    m_Pos = std::move(P.m_Pos);
    return *this;
}

ifs::Particle::~Particle() { }

int ifs::Particle::GetTriangle() const { return m_Tri; }
const Eigen::Vector3d &ifs::Particle::Position() const { return m_Pos; }
Eigen::Vector3d ifs::Particle::Position3D(const ifs::Mesh &M) const
{
    return M.Jacobian(m_Tri) * m_Pos;
}

void ifs::Particle::Move(double Distance, 
                         const ifs::ExpMapUV& Map)
{
    while (Distance > 0.0)
        Distance -= MoveUntilEdge(Distance, Map);
}

void ifs::Particle::Move(const Eigen::Vector2d &Dir, 
                         double Distance, 
                         const ifs::ExpMapUV &Map)
{
    while (Distance > 0.0)
        Distance -= MoveUntilEdge(Dir, Distance, Map);
}

#include <iostream>

double ifs::Particle::MoveUntilEdge(const Eigen::Vector2d &Dir, 
                                    double Distance, 
                                    const ifs::ExpMapUV &Map)
{
    // Get position in UV space
    Eigen::Vector2d uv = Map.GetUV(GetTriangle(), Position());
    // Get direction of movement
    Eigen::Vector2d g = Dir;

    // Convert direction to barycentric
    // uv += g;
    // Eigen::RowVector2d A = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 0));
    // Eigen::RowVector2d B = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 1));
    // Eigen::RowVector2d C = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 2));
    // Eigen::RowVector3d L;
    // igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    // Eigen::Vector3d gbar = L.transpose()  - m_Pos;
    Eigen::Matrix3d A;
    A.setOnes();
    A.col(0).segment<2>(0) = Map.GetUV(Map.GetMesh().Triangles(GetTriangle(), 0));
    A.col(1).segment<2>(0) = Map.GetUV(Map.GetMesh().Triangles(GetTriangle(), 1));
    A.col(2).segment<2>(0) = Map.GetUV(Map.GetMesh().Triangles(GetTriangle(), 2));
    Eigen::Vector3d gbar;
    gbar.setZero();
    gbar.segment<2>(0) = g;
    gbar = A.colPivHouseholderQr().solve(gbar).eval();
    double bd = gbar.sum();
    gbar -= Eigen::Vector3d::Constant(bd / 3.0);

    // Find edge with closest intersection
    int e = -1;
    double d = std::numeric_limits<double>::infinity();
    // Pos + t * Dir = 0
    Eigen::Vector3d t = -m_Pos.cwiseQuotient(gbar);
    for (int j = 0; j < 3; ++j)
    {
        if (gbar[j] >= 0)
            continue;
        t[j] = std::max(0.0, std::min(1 - 1e-9, t[j]));
        if (t[j] > d)
            continue;
        e = j;
        d = t[j];
    }
    // Ensure we have found something
    if (e < 0) // || d < 1e-12)
    {
        std::cerr << "Something went wrong." << std::endl;
        std::cerr << "  Triangle: " << GetTriangle() << std::endl;
        std::cerr << gbar.transpose() << std::endl;
        std::cerr << m_Pos.transpose() << std::endl;
        throw std::runtime_error("Abort");
    }

    // Update position
    m_Pos += std::min(Distance, d) * gbar;

    // If we stay inside, return
    if (Distance < d)
        return Distance;

    // Find barycentric in next triangle
    int ee = Map.GetMesh().EdgeCross(GetTriangle(), e);
    Eigen::Vector3d NewPos;
    NewPos[ee] = 0.0;
    NewPos[(ee + 1) % 3] = m_Pos[(e + 2) % 3];
    NewPos[(ee + 2) % 3] = m_Pos[(e + 1) % 3];
    m_Pos = NewPos;
    // Update triangle index
    int NextTri = Map.GetMesh().TriTriAdj(GetTriangle(), e);
    m_Tri = NextTri;

    // Return traveled distance
    return d;
}

double ifs::Particle::MoveUntilEdge(double Distance, 
                                    const ifs::ExpMapUV& Map)
{
    Eigen::Vector2d g = -Map.GetGrad(GetTriangle(), Position());
    return MoveUntilEdge(g, Distance, Map);
    // // Get position in UV space
    // Eigen::Vector2d uv = Map.GetUV(GetTriangle(), Position());
    // // Get direction of movement
    // Eigen::Vector2d g = -Map.GetGrad(GetTriangle(), Position());

    // // Convert direction to barycentric
    // uv += g;
    // Eigen::RowVector2d A = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 0));
    // Eigen::RowVector2d B = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 1));
    // Eigen::RowVector2d C = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 2));
    // Eigen::RowVector3d L;
    // igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    // Eigen::Vector3d gbar = L.transpose()  - m_Pos;

    // // Find edge with closest intersection
    // int e = -1;
    // double d = std::numeric_limits<double>::infinity();
    // // Pos + t * Dir = 0
    // Eigen::Vector3d t = -m_Pos.cwiseQuotient(gbar);
    // for (int j = 0; j < 3; ++j)
    // {
    //     if (t[j] <= -1e-12)
    //         continue;
    //     if (t[j] > d)
    //         continue;
    //     if (gbar[j] >= 0)
    //         continue;
    //     e = j;
    //     d = std::abs(t[j]);
    // }
    // // Ensure we have found something
    // if (e < 0 || d < 1e-12)
    // {
    //     std::cerr << "Something went wrong." << std::endl;
    //     std::cerr << "  Triangle: " << GetTriangle() << std::endl;
    //     std::cerr << gbar.transpose() << std::endl;
    //     std::cerr << m_Pos.transpose() << std::endl;
    //     throw std::runtime_error("Abort");
    // }

    // // Update position
    // m_Pos += std::min(Distance, d) * gbar;

    // // If we stay inside, return
    // if (Distance < d)
    //     return Distance;

    // // Find barycentric in next triangle
    // int ee = Map.GetMesh().EdgeCross(GetTriangle(), e);
    // Eigen::Vector3d NewPos;
    // NewPos[ee] = 0.0;
    // NewPos[(ee + 1) % 3] = m_Pos[(e + 2) % 3];
    // NewPos[(ee + 2) % 3] = m_Pos[(e + 1) % 3];
    // m_Pos = NewPos;
    // // Update triangle index
    // int NextTri = Map.GetMesh().TriTriAdj(GetTriangle(), e);
    // m_Tri = NextTri;

    // // Return traveled distance
    // return d;


    // uv -= Distance * g;
    // Eigen::RowVector2d A, B, C;
    // Eigen::RowVector3d L;
    // for (int t = 0; t < Map.GetMesh().NumTriangles(); ++t)
    // {
    //     A = Map.GetUV(Map.GetMesh().Triangles(t, 0));
    //     B = Map.GetUV(Map.GetMesh().Triangles(t, 1));
    //     C = Map.GetUV(Map.GetMesh().Triangles(t, 2));
    //     igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    //     if ((L.array() > -1e-12).all() && std::abs(L.sum() - 1) < 1e-12)
    //     {
    //         m_Tri = t;
    //         m_Pos = L;
    //         return Distance;
    //     }
    // }

    // Find edge with closest intersection
    // int e = -1;
    // double d = std::numeric_limits<double>::infinity();
    // double t = -1;
    // Eigen::Matrix2d Mat;
    // Mat.col(0) = g;
    // Eigen::Matrix<double, 3, 2> ST;
    // for (int j = 0; j < 3; ++j)
    // {
    //     // uv + s * g = vj + t * ej
    //     // s * g - t * ej = vj - uv
    //     // [g, -ej] * [s; t] = vj - uv
    //     Eigen::Vector2d vj = Map.GetUV(Map.GetMesh().Triangles(GetTriangle(), (j + 1) % 3));
    //     Mat.col(1) = vj - Map.GetUV(Map.GetMesh().Triangles(GetTriangle(), (j + 2) % 3));
    //     vj -= uv;
    //     Eigen::Vector2d st = Mat.inverse() * vj;
    //     ST.row(j) = st;

    //     // std::cout << j << ": " << st.transpose() << std::endl;

    //     // t must be in [0, 1]
    //     if (st[1] < 0 || st[1] > 1)
    //         continue;
    //     // s must be greater than 0, with some reasonable margin
    //     if (st[0] < 1e-6)
    //         continue;

    //     // Now we must check if distance is shorter than what we found until now
    //     if (st[0] >= d)
    //         continue;
        
    //     d = st[0];
    //     t = st[1];
    //     e = j;
    // }

    // // Ensure we have found something
    // if (e < 0)
    // {
    //     std::cerr << "Something went wrong." << std::endl;
    //     std::cerr << "  Triangle: " << GetTriangle() << std::endl;
    //     std::cerr << ST << std::endl;
    //     std::cerr << m_Pos.transpose() << std::endl;
    //     throw std::runtime_error("Abort");
    // }

    // // If we are inside, just stay there
    // if (Distance < d)
    // {
    //     uv += Distance * g;
    //     Eigen::RowVector2d A = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 0));
    //     Eigen::RowVector2d B = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 1));
    //     Eigen::RowVector2d C = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 2));
    //     Eigen::RowVector3d L;
    //     igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    //     m_Pos = L;
    //     return Distance;
    // }

    // Next triangle
    // int NextTri = Map.GetMesh().TriTriAdj(GetTriangle(), e);
    // uv += d * g;
    // {
    //     Eigen::RowVector3i V{ Map.GetMesh().Triangles(m_Tri, 0),
    //                           Map.GetMesh().Triangles(m_Tri, 1),
    //                           Map.GetMesh().Triangles(m_Tri, 2) };
    //     Eigen::RowVector2d A = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 0));
    //     Eigen::RowVector2d B = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 1));
    //     Eigen::RowVector2d C = Map.GetUV(Map.GetMesh().Triangles(m_Tri, 2));
    //     Eigen::RowVector3d L;
    //     igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    //     std::cout << V << std::endl;
    //     std::cout << L << std::endl;
    // }
    // Eigen::RowVector3i V{ Map.GetMesh().Triangles(NextTri, 0),
    //                       Map.GetMesh().Triangles(NextTri, 1),
    //                       Map.GetMesh().Triangles(NextTri, 2) };
    // Eigen::RowVector2d A = Map.GetUV(Map.GetMesh().Triangles(NextTri, 0));
    // Eigen::RowVector2d B = Map.GetUV(Map.GetMesh().Triangles(NextTri, 1));
    // Eigen::RowVector2d C = Map.GetUV(Map.GetMesh().Triangles(NextTri, 2));
    // Eigen::RowVector3d L;
    // igl::barycentric_coordinates(uv.transpose().eval(), A, B, C, L);
    // std::cout << V << std::endl;
    // std::cout << L << std::endl;
    // std::cout << std::endl;
    // m_Pos = L;
    // // Entering edge
    // int ee = Map.GetMesh().EdgeCross(GetTriangle(), e);
    // // Update barycentric positions
    // // We enter from edge ee+1 -> ee+2
    // // On this side, edge is directed ee+2 -> ee+1
    // // So position on edge is t * ee+1 + (1 - t) * ee+2
    // m_Pos[ee] = 0.0;
    // m_Pos[(ee + 1) % 3] = t;
    // m_Pos[(ee + 2) % 3] = 1 - t;
    // m_Tri = NextTri;

    // // return moved distance
    // return d;






    // // Find intersection to edges
    // // Easier with barycentric coordinates
    // Eigen::Vector3d BDir = M.InvJacobian(m_Tri) * (m_LRF * Dir).stableNormalized();
    // // BDir.stableNormalize();
    // Eigen::Vector3d t = -m_Pos.cwiseQuotient(BDir);

    // // Who's the crossed edge?
    // int e = -1;
    // double d = std::numeric_limits<double>::infinity();
    // for (int j = 0; j < 3; ++j)
    // {
    //     if (t[j] <= -1e-12)
    //         continue;
    //     if (t[j] > d)
    //         continue;
    //     if (BDir[j] >= 0)
    //         continue;
    //     e = j;
    //     d = std::abs(t[j]);
    // }
    // if (e < 0)
    // {
    //     // for (int j = 0; j < 3; ++j)
    //     // {
    //     //     if (std::abs(t[j]) <= 1e-12)
    //     //         continue;
    //     //     if (std::abs(t[j]) > d && d >= 1e-12)
    //     //         continue;
    //     //     e = j;
    //     //     d = t[j];
    //     // }
    //     std::cerr << m_Pos.transpose() << std::endl;
    //     std::cerr << BDir.transpose() << std::endl;
    //     std::cerr << t.transpose() << std::endl;
    //     exit(EXIT_FAILURE);
    // }

    // // How much is that distance in 3D?
    // // Remember || Dir || = 1, meaning || J * BDir || = 1
    // // Dist3D   = || J * (m_Pos + d * BDir) - J * m_Pos || =
    // //          = || d * J * BDir || = d * || J * BDir || = d
    // double Dist3D = d; //(M.Jacobian(m_Tri) * d * BDir).eval().norm();


    // // if (d < 1e-4)
    // //     return Distance;

    // // We end up inside the triangle? (allow for some threshold)
    // if (Distance < Dist3D - 1e-3)
    // {
    //     m_Pos += Distance * BDir;
    //     return Distance;
    // }


    // // Final position
    // m_Pos += d * BDir;

    // // Clamp exactly on the edge
    // m_Pos[e] = 0;
    // m_Pos /= m_Pos.sum();

    // // Change coordinates according to the next triangle
    // // Remember that the opposite edge has coordinate 0, but the other
    // // two vertices are traversed in inverted order
    // Eigen::Vector3d NewPos;
    // int ee = -1;
    // for (ee = 0; ee < 3; ++ee)
    // {
    //     if (M.TriTriAdj(M.TriTriAdj(m_Tri, e), ee) == m_Tri)
    //         break;
    // }
    // NewPos[ee] = 0;
    // NewPos[(ee + 1) % 3] = m_Pos[(e + 2) % 3];
    // NewPos[(ee + 2) % 3] = m_Pos[(e + 1) % 3];
    // m_Pos = NewPos;

    // // Compute local bases
    // int v1 = M.Triangles(m_Tri, (e + 1) % 3);
    // int v2 = M.Triangles(m_Tri, (e + 2) % 3);
    // int v3 = M.Triangles(m_Tri, e);
    // int v4 = M.Triangles(M.TriTriAdj(m_Tri, e), ee);
    // Eigen::Vector3d E1 = (M.Vertex(v2) - M.Vertex(v1)).eval().stableNormalized();
    // Eigen::Vector3d E2 = -E1;
    // Eigen::Vector3d B1 = M.Normal(m_Tri).cross(E1).stableNormalized();
    // Eigen::Vector3d B2 = M.Normal(M.TriTriAdj(m_Tri, e)).cross(E2).stableNormalized();
    // // // This one is more robust if triangles are not oriented coherently
    // // // Though, it's probably less robust if triangles are bad
    // // Eigen::Vector3d B1 = (M.Vertex(v3) - M.Vertex(v1)).eval();
    // // B1 = (B1 - B1.dot(E1) * E1).eval().stableNormalized();
    // // Eigen::Vector3d B2 = (M.Vertex(v4) - M.Vertex(v1)).eval();
    // // B2 = (B2 - B2.dot(E2) * E2).eval().stableNormalized();

    // // Parallel transport of local reference frame
    // for (int i = 0; i < 2; ++i)
    // {
    //     double alpha = m_LRF.col(i).dot(E1);
    //     double beta = m_LRF.col(i).dot(B1);
    //     m_LRF.col(i) = - alpha * E2 - beta * B2;
    // }
    // m_LRF.col(2) = M.Normal(M.TriTriAdj(m_Tri, e));

    // // Next triangle
    // m_Tri = M.TriTriAdj(m_Tri, e);

    // // How much distance has been covered in 3D?
    // return Dist3D;
}
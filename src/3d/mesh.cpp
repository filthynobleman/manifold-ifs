/**
 * @file        mesh.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-03
 */
#include <ifs/3d/mesh.hpp>

#include <igl/readOBJ.h>
#include <igl/per_face_normals.h>
#include <igl/doublearea.h>
#include <igl/edge_lengths.h>

ifs::Mesh::Mesh(const std::string &Filename)
{
    Eigen::MatrixXd _N, _TN;
    igl::readOBJ(Filename, m_V, m_UV, _N, m_T, m_TUV, _TN);
    Init();
}

ifs::Mesh::Mesh(const ifs::Mesh &M)
{
    m_V = M.m_V;
    m_T = M.m_T;
    m_N = M.m_N;
    m_UV = M.m_UV;
    m_TUV = M.m_TUV;
    m_J = M.m_J;
    m_iJ = M.m_iJ;
    m_T2T = M.m_T2T;
    m_ECross = M.m_ECross;
    m_Areas = M.m_Areas;
    m_Edges = M.m_Edges;
}

ifs::Mesh::Mesh(ifs::Mesh &&M)
{
    m_V = std::move(M.m_V);
    m_T = std::move(M.m_T);
    m_N = std::move(M.m_N);
    m_UV = std::move(M.m_UV);
    m_TUV = std::move(M.m_TUV);
    m_J = std::move(M.m_J);
    m_iJ = std::move(M.m_iJ);
    m_T2T = std::move(M.m_T2T);
    m_ECross = std::move(M.m_ECross);
    m_Areas = std::move(M.m_Areas);
    m_Edges = std::move(M.m_Edges);
}

ifs::Mesh& ifs::Mesh::operator=(const ifs::Mesh &M)
{
    m_V = M.m_V;
    m_T = M.m_T;
    m_N = M.m_N;
    m_UV = M.m_UV;
    m_TUV = M.m_TUV;
    m_J = M.m_J;
    m_iJ = M.m_iJ;
    m_T2T = M.m_T2T;
    m_ECross = M.m_ECross;
    m_Areas = M.m_Areas;
    m_Edges = M.m_Edges;

    return *this;
}

ifs::Mesh& ifs::Mesh::operator=(ifs::Mesh &&M)
{
    m_V = std::move(M.m_V);
    m_T = std::move(M.m_T);
    m_N = std::move(M.m_N);
    m_UV = std::move(M.m_UV);
    m_TUV = std::move(M.m_TUV);
    m_J = std::move(M.m_J);
    m_iJ = std::move(M.m_iJ);
    m_T2T = std::move(M.m_T2T);
    m_ECross = std::move(M.m_ECross);
    m_Areas = std::move(M.m_Areas);
    m_Edges = std::move(M.m_Edges);

    return *this;
}

ifs::Mesh::~Mesh() { }

int ifs::Mesh::NumVertices() const { return m_V.rows(); }
int ifs::Mesh::NumTriangles() const { return m_T.rows(); }

const Eigen::MatrixXd &ifs::Mesh::Vertices() const { return m_V; }
Eigen::Vector3d ifs::Mesh::Vertex(int i) const { return m_V.row(i); }
const Eigen::MatrixXi &ifs::Mesh::Triangles() const { return m_T; }
int ifs::Mesh::Triangles(int i, int j) const { return m_T(i, j); }
Eigen::Vector3i ifs::Mesh::Triangle(int i) const { return m_T.row(i); }
const Eigen::MatrixXd &ifs::Mesh::Normals() const { return m_N; }
Eigen::Vector3d ifs::Mesh::Normal(int i) const { return m_N.row(i); }
const Eigen::MatrixXd &ifs::Mesh::UVCoords() const { return m_UV; }
Eigen::Vector2d ifs::Mesh::UVCoord(int i) const { return m_UV.row(i); }
const Eigen::MatrixXi &ifs::Mesh::UVTris() const { return m_TUV; }
int ifs::Mesh::UVTris(int i, int j) const { return m_TUV(i, j); }
Eigen::Vector3i ifs::Mesh::UVTri(int i) const { return m_TUV.row(i); }
const Eigen::Matrix3d &ifs::Mesh::Jacobian(int i) const { return m_J[i]; }
const Eigen::Matrix3d &ifs::Mesh::InvJacobian(int i) const { return m_iJ[i]; }
const Eigen::MatrixXi &ifs::Mesh::TriTriAdj() const { return m_T2T; }
int ifs::Mesh::TriTriAdj(int i, int j) const { return m_T2T(i, j); }
const Eigen::MatrixXi &ifs::Mesh::EdgeCross() const { return m_ECross; }
int ifs::Mesh::EdgeCross(int i, int j) const { return m_ECross(i, j); }
const Eigen::VectorXd &ifs::Mesh::Areas() const { return m_Areas; }
double ifs::Mesh::Area(int i) const { return m_Areas[i]; }
const Eigen::MatrixXd &ifs::Mesh::EdgeLengths() const { return m_Edges; }
double ifs::Mesh::EdgeLength(int i, int j) const { return m_Edges(i, j); }

Eigen::Matrix3d ifs::Mesh::LocalReferenceFrame(int i) const
{
    Eigen::Matrix3d LRF;
    // X axis is edge e01
    // Z axis is the normal
    // Y axis obtained through dot product
    LRF.col(0) = (Vertex(m_T(i, 1)) - Vertex(m_T(i, 0))).normalized();
    LRF.col(2) = Normal(i);
    LRF.col(1) = LRF.col(2).cross(LRF.col(0));
    return LRF;
}



void ifs::Mesh::Init()
{
    // Compute normals
    igl::per_face_normals(m_V, m_T, m_N);
    // Compute areas and edge lengths
    igl::doublearea(m_V, m_T, m_Areas);
    m_Areas *= 0.5;
    igl::edge_lengths(m_V, m_T, m_Edges);
    // Compute unique edges
    std::vector<std::pair<std::pair<int, int>, std::pair<int, int>>> Edges;
    Edges.reserve(3 * NumTriangles());
    for (int i = 0; i < NumTriangles(); ++i)
    {
        for (int j0 = 0; j0 < 3; ++j0)
        {
            int j1 = j0 + 1;
            if (j1 == 3)
                j1 = 0;
            int j2 = j1 + 1;
            if (j2 == 3)
                j2 = 0;
            // Unique reporesentation of edge with smaller vertex index first
            std::pair<int, int> e{ m_T(i, j0), m_T(i, j1) };
            if (e.first > e.second)
                std::swap(e.first, e.second);
            // Which is the triangle and which is the edge index inside the triangle
            std::pair<int, int> tdata{ i, j2 };
            Edges.emplace_back(e, tdata);
        }
    }
    // Sort edges to aggregate uniques
    std::sort(Edges.begin(), Edges.end());

    // Compute adjacency
    m_T2T.setConstant(NumTriangles(), 3, -1);
    m_ECross.setConstant(NumTriangles(), 3, -1);
    for (int i = 0; i < Edges.size(); ++i)
    {
        std::pair<int, int> e1;
        std::pair<int, int> e2{ -1, -1 };
        std::pair<int, int> tdata1;
        std::pair<int, int> tdata2;
        std::tie(e1, tdata1) = Edges[i];
        if (i < Edges.size() - 1)
            std::tie(e2, tdata2) = Edges[i + 1];
        // If boundary edge, it will be different from next edge
        if (e1 != e2)
        {
            // That triangle will have no adjacents
            m_T2T(tdata1.first, tdata1.second) = -1;
            m_ECross(tdata1.first, tdata1.second) = -1;
            continue;
        }
        // If interior edge, first triangle will point on second...
        m_T2T(tdata1.first, tdata1.second) = tdata2.first;
        m_ECross(tdata1.first, tdata1.second) = tdata2.second;
        // ... and second triangle will point on first
        m_T2T(tdata2.first, tdata2.second) = tdata1.first;
        m_ECross(tdata2.first, tdata2.second) = tdata1.second;

        // Be sure to skip next iteration
        i++;
    }

    // Compute barycentric conversion matrices
    m_J.resize(NumTriangles());
    m_iJ.resize(NumTriangles());
    // This can be done in parallel, since Jacobian vectors are preallocated
    #pragma omp parallel for
    for (int i = 0; i < NumTriangles(); ++i)
    {
        // Get 3D positions of triangle
        Eigen::Matrix3d V3D;
        for (int j = 0; j < 3; ++j)
            V3D.col(j) = Vertex(Triangles(i, j));

        // From barycentric to 3D
        // J * I = V3D -> J = V3D
        m_J[i] = V3D;
        // From 3D to barycentric
        m_iJ[i] = V3D.inverse();
        // m_iJ[i].setIdentity();
        // V3D.ldlt().solveInPlace(m_iJ[i]);
    }
}
/**
 * @file        geodesics.cpp
 *
 * @brief       Geodesic distance and log-map direction solvers.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/3d/geodesics.hpp>

#include <ifs/utils/exact_geodesic.h>

#include <igl/cotmatrix.h>
#include <igl/massmatrix.h>
#include <igl/grad.h>

#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <vector>


namespace
{

using SpMat = Eigen::SparseMatrix<double>;

constexpr double INF = std::numeric_limits<double>::infinity();

Eigen::Vector3d Barycenter(const ifs::Mesh& M, int Tri)
{
    return (M.Vertex(M.Triangles(Tri, 0)) +
            M.Vertex(M.Triangles(Tri, 1)) +
            M.Vertex(M.Triangles(Tri, 2))) / 3.0;
}

// Flags the vertices reachable from the source triangle through edge adjacency.
std::vector<char> ReachableVertices(const ifs::Mesh& M, int SourceTri)
{
    std::vector<char> TriSeen(M.NumTriangles(), 0);
    std::vector<char> VertSeen(M.NumVertices(), 0);
    std::vector<int> Stack{ SourceTri };
    TriSeen[SourceTri] = 1;
    while (!Stack.empty())
    {
        int t = Stack.back();
        Stack.pop_back();
        for (int k = 0; k < 3; ++k)
        {
            int v = M.Triangles(t, k);
            if (VertSeen[v])
                continue;
            VertSeen[v] = 1;
            // Visit through vertices, so that non-manifold vertices do not disconnect regions
            for (int i = M.VTOffsets()[v]; i < M.VTOffsets()[v + 1]; ++i)
            {
                int tt = M.VTList()[i];
                if (!TriSeen[tt])
                {
                    TriSeen[tt] = 1;
                    Stack.push_back(tt);
                }
            }
        }
    }
    return VertSeen;
}

} // anonymous namespace



ifs::GeodesicMethod ifs::ParseGeodesicMethod(const std::string &Name)
{
    std::string s = Name;
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "exact")
        return GeodesicMethod::EXACT;
    if (s == "heat")
        return GeodesicMethod::HEAT;
    if (s == "fmm" || s == "fast_marching" || s == "fastmarching")
        return GeodesicMethod::FAST_MARCHING;
    throw std::invalid_argument("Unknown geodesic method \"" + Name + "\". Valid values are exact, heat, fmm.");
}

std::string ifs::ToString(GeodesicMethod Method)
{
    switch (Method)
    {
    case GeodesicMethod::EXACT:         return "exact";
    case GeodesicMethod::HEAT:          return "heat";
    case GeodesicMethod::FAST_MARCHING: return "fmm";
    }
    return "unknown";
}

Eigen::Matrix3d ifs::TriangleFrame(const ifs::Mesh &M, int Tri)
{
    Eigen::Matrix3d J;
    Eigen::Vector3d e1 = M.Vertex(M.Triangles(Tri, 1)) - M.Vertex(M.Triangles(Tri, 0));
    Eigen::Vector3d e2 = M.Vertex(M.Triangles(Tri, 2)) - M.Vertex(M.Triangles(Tri, 0));
    e1.stableNormalize();
    e2 = (e2 - e2.dot(e1) * e1).stableNormalized();
    J.row(0) = e1.transpose();
    J.row(1) = e2.transpose();
    J.row(2) = M.Normal(Tri).transpose();
    return J;
}



struct ifs::GeodesicSolver::HeatData
{
    Eigen::SimplicialLDLT<SpMat> Heat;      // (M - t L)
    Eigen::SimplicialLDLT<SpMat> Poisson;   // (-L + eps M)
    SpMat Grad;                             // 3F x V
    SpMat GradTA;                           // V x 3F, G^T * diag(face areas)
};


ifs::GeodesicSolver::GeodesicSolver(const ifs::Mesh &M,
                                    GeodesicMethod Method,
                                    double HeatTimeScale)
    : m_Mesh(M), m_Method(Method)
{
    if (m_Method != GeodesicMethod::HEAT)
        return;

    auto Data = std::make_shared<HeatData>();

    SpMat L, Mass;
    igl::cotmatrix(M.Vertices(), M.Triangles(), L);
    igl::massmatrix(M.Vertices(), M.Triangles(), igl::MASSMATRIX_TYPE_VORONOI, Mass);
    igl::grad(M.Vertices(), M.Triangles(), Data->Grad);

    // Face areas, repeated for x, y and z blocks of the gradient
    const int F = M.NumTriangles();
    Eigen::VectorXd A3(3 * F);
    for (int k = 0; k < 3; ++k)
        A3.segment(k * F, F) = M.Areas();
    Data->GradTA = Data->Grad.transpose() * A3.asDiagonal();

    double h = M.MeanEdgeLength();
    double t = HeatTimeScale * h * h;

    SpMat HeatOp = Mass - t * L;
    Data->Heat.compute(HeatOp);
    if (Data->Heat.info() != Eigen::Success)
        throw std::runtime_error("Heat method: cannot factorize the heat operator.");

    // -L is only semidefinite (constants are in its kernel). A tiny mass shift makes it
    // definite without visibly biasing the solution, since the right-hand side
    // G^T A X is always orthogonal to constants.
    double Eps = 1e-10 / (h * h);
    SpMat PoissonOp = -L + Eps * Mass;
    Data->Poisson.compute(PoissonOp);
    if (Data->Poisson.info() != Eigen::Success)
        throw std::runtime_error("Heat method: cannot factorize the Poisson operator.");

    m_Heat = Data;
}


void ifs::GeodesicSolver::Solve(int SourceTri,
                                Eigen::VectorXd &D,
                                Eigen::MatrixXd &Dir) const
{
    if (SourceTri < 0 || SourceTri >= m_Mesh.NumTriangles())
        throw std::out_of_range("Source triangle " + std::to_string(SourceTri) + " is out of range.");

    switch (m_Method)
    {
    case GeodesicMethod::EXACT:
        SolveExact(SourceTri, D, Dir);
        return;
    case GeodesicMethod::HEAT:
        SolveHeat(SourceTri, D);
        PropagateLogMapDirections(m_Mesh, SourceTri, D, Dir);
        break;
    case GeodesicMethod::FAST_MARCHING:
        SolveFastMarching(SourceTri, D, Dir);
        break;
    }

    // Vertices that cannot be reached get a zero distance and direction. Particles
    // never get there, since they move continuously on the source's component.
    std::vector<char> Reach = ReachableVertices(m_Mesh, SourceTri);
    for (int v = 0; v < m_Mesh.NumVertices(); ++v)
        if (!Reach[v] || !std::isfinite(D[v]))
            D[v] = 0.0;
    for (int v = 0; v < m_Mesh.NumVertices(); ++v)
        if (!Reach[v])
            Dir.row(v).setZero();
}


void ifs::GeodesicSolver::SolveExact(int SourceTri,
                                     Eigen::VectorXd &D,
                                     Eigen::MatrixXd &Dir) const
{
    const ifs::Mesh& M = m_Mesh;
    Eigen::VectorXi VS(0);
    Eigen::VectorXi FS(1);
    FS[0] = SourceTri;
    Eigen::VectorXi VT = Eigen::VectorXi::LinSpaced(M.NumVertices(), 0, M.NumVertices() - 1);
    Eigen::VectorXi FT(0);
    Eigen::MatrixXd G3D;
    igl::exact_geodesic(M.Vertices(), M.Triangles(), VS, FS, VT, FT, D, G3D);

    // Initial directions to the source frame (the frame is orthonormal: inverse = transpose)
    Eigen::Matrix3d J = ifs::TriangleFrame(M, SourceTri);
    Eigen::MatrixXd G = G3D * J.transpose();
    Dir.resize(M.NumVertices(), 2);
    for (int v = 0; v < M.NumVertices(); ++v)
    {
        Eigen::Vector2d g = G.row(v).head<2>().transpose();
        double n = g.norm();
        if (!std::isfinite(D[v]) || !(n > 0.0))
        {
            // Unreachable vertex
            if (!std::isfinite(D[v]))
                D[v] = 0.0;
            Dir.row(v).setZero();
            continue;
        }
        Dir.row(v) = (g / n).transpose();
    }
}


void ifs::GeodesicSolver::SolveHeat(int SourceTri,
                                    Eigen::VectorXd &D) const
{
    const ifs::Mesh& M = m_Mesh;
    const HeatData& H = *m_Heat;
    const int F = M.NumTriangles();

    // 1. Diffuse a unit of heat placed at the source barycenter
    Eigen::VectorXd u0 = Eigen::VectorXd::Zero(M.NumVertices());
    for (int k = 0; k < 3; ++k)
        u0[M.Triangles(SourceTri, k)] += 1.0 / 3.0;
    Eigen::VectorXd u = H.Heat.solve(u0);

    // 2. Normalized negative gradient
    Eigen::VectorXd Gu = H.Grad * u;
    Eigen::VectorXd X(3 * F);
    for (int f = 0; f < F; ++f)
    {
        Eigen::Vector3d g{ Gu[f], Gu[F + f], Gu[2 * F + f] };
        double n = g.norm();
        if (!(n > 1e-300) || !std::isfinite(n))
            g.setZero();
        else
            g /= -n;
        X[f] = g.x();
        X[F + f] = g.y();
        X[2 * F + f] = g.z();
    }

    // 3. Recover the distance from its gradient: (-L) phi = G^T A X
    Eigen::VectorXd b = H.GradTA * X;
    D = H.Poisson.solve(b);

    // 4. Shift so that the source barycenter has zero distance
    double Shift = 0.0;
    for (int k = 0; k < 3; ++k)
        Shift += D[M.Triangles(SourceTri, k)] / 3.0;
    D.array() -= Shift;
    D = D.cwiseMax(0.0);
}


void ifs::GeodesicSolver::SolveFastMarching(int SourceTri,
                                            Eigen::VectorXd &D,
                                            Eigen::MatrixXd &Dir) const
{
    const ifs::Mesh& M = m_Mesh;
    const int NV = M.NumVertices();
    D.setConstant(NV, INF);
    std::vector<char> Accepted(NV, 0);
    // Upwind characteristic of each vertex: the backward ray hits the segment
    // (Parent0, Parent1) at Weight * x_Parent0 + (1 - Weight) * x_Parent1
    std::vector<int> Parent0(NV, -1), Parent1(NV, -1);
    std::vector<double> Weight(NV, 1.0);
    std::vector<int> AcceptOrder;
    AcceptOrder.reserve(NV);

    using Entry = std::pair<double, int>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> Heap;

    // Exact initialization on the source triangle
    Eigen::Vector3d c = Barycenter(M, SourceTri);
    for (int k = 0; k < 3; ++k)
    {
        int v = M.Triangles(SourceTri, k);
        D[v] = (M.Vertex(v) - c).norm();
        Heap.emplace(D[v], v);
    }

    // Kimmel-Sethian triangle update: value at x3 from known values T1 at x1 and T2 at x2.
    // Returns +inf if the characteristic does not come from inside the triangle.
    auto TriUpdate = [](const Eigen::Vector3d& x1, double T1,
                        const Eigen::Vector3d& x2, double T2,
                        const Eigen::Vector3d& x3,
                        double& W1) -> double
    {
        Eigen::Vector3d e1 = x1 - x3;
        Eigen::Vector3d e2 = x2 - x3;
        Eigen::Matrix2d Gram;
        Gram << e1.dot(e1), e1.dot(e2),
                e1.dot(e2), e2.dot(e2);
        double Det = Gram.determinant();
        if (!(Det > 1e-14 * Gram(0, 0) * Gram(1, 1)))
            return INF;
        Eigen::Matrix2d Q = Gram.inverse();
        Eigen::Vector2d One{ 1.0, 1.0 };
        Eigen::Vector2d d{ T1, T2 };
        double a = One.dot(Q * One);
        double b = One.dot(Q * d);
        double cc = d.dot(Q * d) - 1.0;
        double Disc = b * b - a * cc;
        if (Disc < 0.0)
            return INF;
        double p = (b + std::sqrt(Disc)) / a;
        if (p < std::max(T1, T2))
            return INF;
        // Upwind condition: the backward characteristic -grad(T) at x3 lies in the wedge
        Eigen::Vector2d Mu = Q * (p * One - d);
        if (Mu[0] < 0.0 || Mu[1] < 0.0 || !(Mu.sum() > 0.0))
            return INF;
        W1 = Mu[0] / Mu.sum();
        return p;
    };

    while (!Heap.empty())
    {
        auto [d, v] = Heap.top();
        Heap.pop();
        if (Accepted[v] || d > D[v])
            continue;
        Accepted[v] = 1;
        AcceptOrder.push_back(v);
        Eigen::Vector3d xv = M.Vertex(v);

        for (int i = M.VTOffsets()[v]; i < M.VTOffsets()[v + 1]; ++i)
        {
            int t = M.VTList()[i];
            for (int k = 0; k < 3; ++k)
            {
                int w = M.Triangles(t, k);
                if (w == v || Accepted[w])
                    continue;
                int u = M.Triangles(t, 0) ^ M.Triangles(t, 1) ^ M.Triangles(t, 2) ^ v ^ w;
                Eigen::Vector3d xw = M.Vertex(w);
                double Cand = D[v] + (xw - xv).norm();
                int P0 = v, P1 = v;
                double W = 1.0;
                if (Accepted[u])
                {
                    double W1 = 1.0;
                    double Tri = TriUpdate(xv, D[v], M.Vertex(u), D[u], xw, W1);
                    if (Tri < Cand)
                    {
                        Cand = Tri;
                        P1 = u;
                        W = W1;
                    }
                }
                if (Cand < D[w])
                {
                    D[w] = Cand;
                    Parent0[w] = P0;
                    Parent1[w] = P1;
                    Weight[w] = W;
                    Heap.emplace(Cand, w);
                }
            }
        }
    }

    // Directions: constant along characteristics, so interpolate them from the
    // upwind segment that produced each distance value
    std::vector<char> Done;
    SeedLogMapDirections(M, SourceTri, D, Dir, Done);
    for (int v : AcceptOrder)
    {
        if (Done[v] || Parent0[v] < 0)
            continue;
        int a = Parent0[v], b = Parent1[v];
        Eigen::Vector2d g = Weight[v] * Dir.row(a).transpose() + (1.0 - Weight[v]) * Dir.row(b).transpose();
        double n = g.norm();
        if (n < 1e-6)
            g = (Weight[v] >= 0.5 ? Dir.row(a) : Dir.row(b)).transpose();
        else
            g /= n;
        Dir.row(v) = g.transpose();
        Done[v] = 1;
    }
}


void ifs::SeedLogMapDirections(const ifs::Mesh &M,
                               int SourceTri,
                               const Eigen::VectorXd &D,
                               Eigen::MatrixXd &Dir,
                               std::vector<char> &Done,
                               double SeedRadius)
{
    const int NV = M.NumVertices();
    Dir.setZero(NV, 2);
    Done.assign(NV, 0);
    if (SeedRadius < 0.0)
        SeedRadius = 3.0 * M.MeanEdgeLength();

    // Close to the source the surface is nearly flat, and the projection onto the
    // source tangent plane preserves angles up to second order. Numerical directions
    // are the least reliable right there (the distance is a cone, poorly resolved by
    // a piecewise linear field) and errors would then be carried along characteristics.
    Eigen::Matrix3d J = ifs::TriangleFrame(M, SourceTri);
    Eigen::Vector3d c = Barycenter(M, SourceTri);
    auto Seed = [&](int v)
    {
        Eigen::Vector2d p = (J * (M.Vertex(v) - c)).head<2>();
        if (!(p.norm() > 0.0))
            return;
        Dir.row(v) = p.normalized().transpose();
        Done[v] = 1;
    };
    for (int k = 0; k < 3; ++k)
        Seed(M.Triangles(SourceTri, k));

    // Grow from the source triangle through vertices within the seed radius, so that
    // other sheets of the surface passing nearby (in 3D) are not seeded
    std::vector<int> Stack{ M.Triangles(SourceTri, 0), M.Triangles(SourceTri, 1), M.Triangles(SourceTri, 2) };
    std::vector<char> Seen(NV, 0);
    for (int v : Stack)
        Seen[v] = 1;
    while (!Stack.empty())
    {
        int v = Stack.back();
        Stack.pop_back();
        for (int i = M.VTOffsets()[v]; i < M.VTOffsets()[v + 1]; ++i)
        {
            int t = M.VTList()[i];
            for (int k = 0; k < 3; ++k)
            {
                int w = M.Triangles(t, k);
                if (Seen[w])
                    continue;
                Seen[w] = 1;
                if (std::isfinite(D[w]) && D[w] < SeedRadius)
                {
                    Seed(w);
                    Stack.push_back(w);
                }
            }
        }
    }
}



void ifs::PropagateLogMapDirections(const ifs::Mesh &M,
                                    int SourceTri,
                                    const Eigen::VectorXd &D,
                                    Eigen::MatrixXd &Dir)
{
    const int NV = M.NumVertices();
    const int NF = M.NumTriangles();
    std::vector<char> Done;
    SeedLogMapDirections(M, SourceTri, D, Dir, Done);

    // Per-face gradient of the (piecewise linear) distance field
    std::vector<Eigen::Vector3d> FGrad(NF);
    #pragma omp parallel for
    for (int f = 0; f < NF; ++f)
    {
        Eigen::Vector3d d{ D[M.Triangles(f, 0)], D[M.Triangles(f, 1)], D[M.Triangles(f, 2)] };
        FGrad[f] = M.BaryGradient(f).transpose() * d;
    }

    // Visit vertices by increasing distance, so that upwind neighbors come first
    std::vector<int> Order(NV);
    std::iota(Order.begin(), Order.end(), 0);
    std::sort(Order.begin(), Order.end(), [&D](int a, int b) { return D[a] < D[b]; });

    // Tries to write r = alpha * ea + beta * eb with alpha, beta >= 0.
    // Returns the weight of a on the opposite edge, or a negative number on failure.
    auto WedgeWeight = [](const Eigen::Vector3d& r,
                          const Eigen::Vector3d& ea,
                          const Eigen::Vector3d& eb) -> double
    {
        Eigen::Matrix2d Gram;
        Gram << ea.dot(ea), ea.dot(eb),
                ea.dot(eb), eb.dot(eb);
        double Det = Gram.determinant();
        if (!(Det > 1e-14 * Gram(0, 0) * Gram(1, 1)))
            return -1.0;
        Eigen::Vector2d ab = Gram.inverse() * Eigen::Vector2d{ r.dot(ea), r.dot(eb) };
        const double Tol = -1e-9 * (std::abs(ab[0]) + std::abs(ab[1]));
        if (ab[0] < Tol || ab[1] < Tol || ab.sum() <= 0.0)
            return -1.0;
        double wa = std::max(0.0, ab[0]) / std::max(1e-300, std::max(0.0, ab[0]) + std::max(0.0, ab[1]));
        return std::min(1.0, wa);
    };

    // Blends two upwind directions; falls back to the dominant one when they cancel out
    auto Blend = [&Dir, &Done](int a, double wa, int b) -> Eigen::Vector2d
    {
        double wb = 1.0 - wa;
        if (!Done[a] && !Done[b])
            return Eigen::Vector2d::Zero();
        if (!Done[a])
            return Dir.row(b).transpose();
        if (!Done[b])
            return Dir.row(a).transpose();
        Eigen::Vector2d g = wa * Dir.row(a).transpose() + wb * Dir.row(b).transpose();
        double n = g.norm();
        if (n < 1e-6)
            return (wa >= wb ? Dir.row(a) : Dir.row(b)).transpose();
        return g / n;
    };

    auto Process = [&](int v) -> bool
    {
        Eigen::Vector3d xv = M.Vertex(v);
        const int Begin = M.VTOffsets()[v];
        const int End = M.VTOffsets()[v + 1];

        // Vertex gradient as area-weighted average of incident face gradients
        Eigen::Vector3d g = Eigen::Vector3d::Zero();
        for (int i = Begin; i < End; ++i)
            g += M.Area(M.VTList()[i]) * FGrad[M.VTList()[i]];

        Eigen::Vector2d Result = Eigen::Vector2d::Zero();
        bool Found = false;
        // First attempt with the vertex gradient, then with each face gradient
        for (int Attempt = 0; Attempt < 2 && !Found; ++Attempt)
        {
            for (int i = Begin; i < End && !Found; ++i)
            {
                int t = M.VTList()[i];
                Eigen::Vector3d r = -(Attempt == 0 ? g : FGrad[t]);
                if (!(r.squaredNorm() > 0.0))
                    continue;
                int k = 0;
                while (M.Triangles(t, k) != v)
                    ++k;
                int a = M.Triangles(t, (k + 1) % 3);
                int b = M.Triangles(t, (k + 2) % 3);
                double wa = WedgeWeight(r, M.Vertex(a) - xv, M.Vertex(b) - xv);
                if (wa < 0.0)
                    continue;
                Eigen::Vector2d Cand = Blend(a, wa, b);
                if (Cand.squaredNorm() > 0.0)
                {
                    Result = Cand;
                    Found = true;
                }
            }
        }

        // Fallback: copy the direction of the best processed neighbor (Dijkstra parent)
        if (!Found)
        {
            double Best = INF;
            for (int i = Begin; i < End; ++i)
            {
                int t = M.VTList()[i];
                for (int k = 0; k < 3; ++k)
                {
                    int u = M.Triangles(t, k);
                    if (u == v || !Done[u])
                        continue;
                    double Cand = D[u] + (M.Vertex(u) - xv).norm();
                    if (Cand < Best)
                    {
                        Best = Cand;
                        Result = Dir.row(u).transpose();
                        Found = true;
                    }
                }
            }
        }

        if (Found)
        {
            Dir.row(v) = Result.transpose();
            Done[v] = 1;
        }
        return Found;
    };

    std::vector<int> Pending;
    for (int v : Order)
        if (!Done[v] && !Process(v))
            Pending.push_back(v);

    // Vertices whose neighbors were not ready (noisy distances) are retried until
    // no more progress is possible (only unreachable vertices remain)
    bool Progress = true;
    while (!Pending.empty() && Progress)
    {
        Progress = false;
        std::vector<int> Next;
        for (int v : Pending)
        {
            if (Process(v))
                Progress = true;
            else
                Next.push_back(v);
        }
        Pending.swap(Next);
    }
}

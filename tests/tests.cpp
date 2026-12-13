/**
 * @file        tests.cpp
 *
 * @brief       Self-contained test suite (no external framework), driven by CTest.
 *              Usage: IFSTests <mesh|geodesics|walk|traversal|image|all>
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/3d/mesh.hpp>
#include <ifs/3d/geodesics.hpp>
#include <ifs/3d/expuv.hpp>
#include <ifs/3d/particle.hpp>
#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/utils/baker.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/utils/utils.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <vector>


namespace
{

int g_Failures = 0;

#define CHECK(cond, msg)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            ++g_Failures;                                                       \
            std::cerr << "  FAILED: " << msg << "  [" #cond "]  ("             \
                      << __FILE__ << ':' << __LINE__ << ")" << std::endl;      \
        }                                                                       \
    } while (0)

std::string Sample(const std::string& Name)
{
    return std::string(IFS_SAMPLES_DIR) + "/meshes/" + Name;
}

double Seconds(std::chrono::steady_clock::time_point Start)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - Start).count();
}

double Percentile(std::vector<double> v, double p)
{
    if (v.empty())
        return 0.0;
    std::sort(v.begin(), v.end());
    size_t i = std::min(v.size() - 1, (size_t)std::floor(p * (v.size() - 1)));
    return v[i];
}

bool ValidPosition(const ifs::Particle& P, const ifs::Mesh& M)
{
    const Eigen::Vector3d& L = P.Position();
    return P.GetTriangle() >= 0 && P.GetTriangle() < M.NumTriangles() &&
           L.allFinite() && (L.array() >= -1e-12).all() && std::abs(L.sum() - 1.0) < 1e-9;
}


// Adjacency must be symmetric and adjacent triangles must share the crossed edge
void TestMesh()
{
    for (const char* Name : { "bird.obj", "icosphere.obj", "pocket.obj", "cats.obj" })
    {
        ifs::Mesh M(Sample(Name));
        int Bad = 0;
        for (int t = 0; t < M.NumTriangles(); ++t)
        {
            for (int e = 0; e < 3; ++e)
            {
                int n = M.TriTriAdj(t, e);
                if (n < 0)
                    continue;
                int ee = M.EdgeCross(t, e);
                if (M.TriTriAdj(n, ee) != t || M.EdgeCross(n, ee) != e)
                    ++Bad;
                // Same unordered edge
                int a = M.Triangles(t, (e + 1) % 3), b = M.Triangles(t, (e + 2) % 3);
                int c = M.Triangles(n, (ee + 1) % 3), d = M.Triangles(n, (ee + 2) % 3);
                if (std::min(a, b) != std::min(c, d) || std::max(a, b) != std::max(c, d))
                    ++Bad;
                // Same-direction flag must agree with the actual vertex order
                if (M.EdgeSameDirection(t, e) != (a == c))
                    ++Bad;
            }
            // Barycentric gradients: sum to zero, and grad(lambda_k) . (x_k - x_j) = 1
            const Eigen::Matrix3d& G = M.BaryGradient(t);
            if (M.Area(t) > 0.0)
            {
                Eigen::Vector3d s = G.colwise().sum().transpose();
                double Scale = G.cwiseAbs().maxCoeff();
                if (s.norm() > 1e-9 * Scale)
                    ++Bad;
                Eigen::Vector3d e01 = M.Vertex(M.Triangles(t, 0)) - M.Vertex(M.Triangles(t, 1));
                if (std::abs(G.row(0).dot(e01) - 1.0) > 1e-6)
                    ++Bad;
            }
        }
        std::cout << "  " << Name << ": " << M.NumTriangles() << " triangles, "
                  << M.NumNonManifoldEdges() << " non-manifold edges" << std::endl;
        CHECK(Bad == 0, Name << ": " << Bad << " adjacency inconsistencies");
    }
}


// Approximate methods must stay close to exact geodesics
void TestGeodesics()
{
    for (const char* Name : { "icosphere.obj", "bird.obj" })
    {
        ifs::Mesh M(Sample(Name));
        const int Src = M.NumTriangles() / 3;

        auto T0 = std::chrono::steady_clock::now();
        ifs::GeodesicSolver Exact(M, ifs::GeodesicMethod::EXACT);
        Eigen::VectorXd De;
        Eigen::MatrixXd Ge;
        Exact.Solve(Src, De, Ge);
        double TExact = Seconds(T0);

        // Direction propagation alone, fed with exact distances
        {
            Eigen::MatrixXd Gp;
            ifs::PropagateLogMapDirections(M, Src, De, Gp);
            double Scale = De.maxCoeff();
            std::vector<double> AngErr;
            for (int v = 0; v < M.NumVertices(); ++v)
            {
                if (De[v] < 0.05 * Scale || De[v] >= 0.8 * Scale)
                    continue;
                double c = std::max(-1.0, std::min(1.0, Gp.row(v).dot(Ge.row(v))));
                AngErr.push_back(std::acos(c) * 180.0 / ifs::PI);
            }
            std::cout << "  " << Name << " propagation from exact distances: dir. err median "
                      << Percentile(AngErr, 0.5) << " deg, p90 " << Percentile(AngErr, 0.9) << " deg" << std::endl;
        }

        for (ifs::GeodesicMethod Method : { ifs::GeodesicMethod::FAST_MARCHING, ifs::GeodesicMethod::HEAT })
        {
            T0 = std::chrono::steady_clock::now();
            ifs::GeodesicSolver Solver(M, Method);
            double TSetup = Seconds(T0);
            T0 = std::chrono::steady_clock::now();
            Eigen::VectorXd D;
            Eigen::MatrixXd G;
            Solver.Solve(Src, D, G);
            double TSolve = Seconds(T0);

            // Errors relative to the diameter-ish scale, ignoring the immediate source
            // neighborhood where relative errors are meaningless
            double Scale = De.maxCoeff();
            std::vector<double> DistErr, AngErr;
            for (int v = 0; v < M.NumVertices(); ++v)
            {
                if (De[v] < 0.05 * Scale)
                    continue;
                DistErr.push_back(std::abs(D[v] - De[v]) / Scale);
                // Directions are unreliable close to the cut locus; skip the farthest band
                if (De[v] < 0.8 * Scale)
                {
                    double c = std::max(-1.0, std::min(1.0, G.row(v).dot(Ge.row(v))));
                    AngErr.push_back(std::acos(c) * 180.0 / ifs::PI);
                }
            }
            double MeanDist = 0.0;
            for (double e : DistErr)
                MeanDist += e;
            MeanDist /= std::max<size_t>(1, DistErr.size());
            double MedAng = Percentile(AngErr, 0.5);
            double P90Ang = Percentile(AngErr, 0.9);

            std::cout << "  " << Name << " " << ifs::ToString(Method)
                      << ": mean dist. err " << 100 * MeanDist << "% of max, "
                      << "dir. err median " << MedAng << " deg, p90 " << P90Ang << " deg; "
                      << "time " << TSetup << " s setup + " << TSolve << " s solve "
                      << "(exact " << TExact << " s)" << std::endl;
            CHECK(MeanDist < 0.03, Name << " " << ifs::ToString(Method) << ": distance error too large");
            CHECK(MedAng < 5.0, Name << " " << ifs::ToString(Method) << ": median direction error too large");
            CHECK(P90Ang < 15.0, Name << " " << ifs::ToString(Method) << ": p90 direction error too large");
        }
    }
}


// Moving toward an attractor by d must reduce its distance by (about) d
void TestWalk()
{
    ifs::Mesh M(Sample("icosphere.obj"));
    for (ifs::GeodesicMethod Method : { ifs::GeodesicMethod::EXACT, ifs::GeodesicMethod::FAST_MARCHING })
    {
        ifs::GeodesicSolver Solver(M, Method);
        ifs::ExpMapUV Map(Solver, 0);
        std::cout << "  " << ifs::ToString(Method) << ": " << Map.NumInvalidTriangles()
                  << " folded triangles in the log map" << std::endl;

        std::vector<double> Errs;
        int Irregular = 0;
        unsigned int State = 12345u;
        const int N = 2000;
        for (int i = 0; i < N; ++i)
        {
            State = ifs::RandHash(State);
            int t = State % M.NumTriangles();
            State = ifs::RandHash(State);
            double a = (State % 1000) / 1000.0;
            State = ifs::RandHash(State);
            double b = (State % 1000) / 1000.0 * (1.0 - a);
            ifs::Particle P(t, Eigen::Vector3d{ a, b, 1.0 - a - b });
            double D0 = Map.GetDistance(P.GetTriangle(), P.Position());
            double Step = 0.5 * D0;
            ifs::MoveStatus S = P.Move(Step, Map);
            if (S != ifs::MoveStatus::OK)
                ++Irregular;
            CHECK(ValidPosition(P, M), "invalid position after a walk");
            double D1 = Map.GetDistance(P.GetTriangle(), P.Position());
            Errs.push_back(std::abs((D0 - D1) - Step) / std::max(1e-12, D0));
        }
        double Med = Percentile(Errs, 0.5);
        double P95 = Percentile(Errs, 0.95);
        std::cout << "  " << ifs::ToString(Method) << ": relative error of traveled distance median "
                  << Med << ", p95 " << P95 << ", irregular moves " << Irregular << '/' << N << std::endl;
        CHECK(Med < 0.01, "walk distance median error too large");
        CHECK(P95 < 0.05, "walk distance p95 error too large");
        CHECK(Irregular <= N / 100, "too many irregular moves");
    }

    // Placement along fixed directions: attractors at the same distance from the source
    ifs::GeodesicSolver Solver(M, ifs::GeodesicMethod::EXACT);
    ifs::ExpMapUV Src(Solver, 100);
    for (int i = 0; i < 8; ++i)
    {
        double a = 2.0 * ifs::PI * i / 8.0;
        ifs::Particle P(100, M);
        ifs::MoveStatus S = P.Move(Eigen::Vector2d{ std::cos(a), std::sin(a) }, 0.5, Src);
        double D = Src.GetDistance(P.GetTriangle(), P.Position());
        CHECK(S == ifs::MoveStatus::OK, "placement walk did not complete");
        CHECK(std::abs(D - 0.5) < 0.02, "placement walk reached distance " << D << " instead of 0.5");
    }
}


// Full simulations on every sample: no crash, valid positions, (almost) no irregular moves
void TestTraversal()
{
    struct Case { const char* Mesh; int Src; int NAttr; double Scale; double Attr; ifs::GeodesicMethod Method; };
    const std::vector<Case> Cases = {
        { "bird.obj",      140,   4, 1.0, 0.5,   ifs::GeodesicMethod::EXACT },
        { "bird.obj",      140,   4, 1.0, 0.5,   ifs::GeodesicMethod::HEAT },
        { "icosphere.obj", 4877,  3, 1.0, 0.5,   ifs::GeodesicMethod::FAST_MARCHING },
        { "pocket.obj",    12524, 5, 2.0, 0.382, ifs::GeodesicMethod::FAST_MARCHING },
        { "cats.obj",      21985, 3, 5.0, 0.5,   ifs::GeodesicMethod::HEAT },
    };
    for (const Case& C : Cases)
    {
        ifs::Mesh M(Sample(C.Mesh));
        auto T0 = std::chrono::steady_clock::now();
        ifs::IFS3D Sys(M, C.Src, C.NAttr, C.Scale, C.Attr, C.Method);
        double TSys = Seconds(T0);
        const int N = 20000, K = 50;
        ifs::Simulation3D Sim(Sys, N, ifs::SimulationType::NO_DUPLICATE);
        T0 = std::chrono::steady_clock::now();
        Sim.ApplySteps(K);
        double TSim = Seconds(T0);

        int Invalid = 0;
        for (int i = 0; i < Sim.NumParticles(); ++i)
            if (!ValidPosition(Sim.GetParticle(i), M))
                ++Invalid;
        long long Irr = Sim.NumIrregularMoves();
        double Frac = (double)Irr / ((double)N * K);
        std::cout << "  " << C.Mesh << " (" << ifs::ToString(C.Method) << "): maps " << TSys
                  << " s, " << N << "x" << K << " steps " << TSim << " s, irregular moves "
                  << Irr << " (" << 100 * Frac << "%)" << std::endl;
        CHECK(Invalid == 0, C.Mesh << ": " << Invalid << " particles in invalid positions");
        CHECK(Frac < 1e-3, C.Mesh << ": too many irregular moves");
    }
}


void TestImage()
{
    namespace fs = std::filesystem;
    fs::path Out = fs::temp_directory_path() / "ifs_test_image.png";
    {
        ifs::Image A(64, 32, 4);
        A.SetPixel(3, 4, 10, 20, 30, 40);
        ifs::Image B = A;      // copy
        ifs::Image C(8, 8, 1);
        C = B;                 // copy assignment (used to leak)
        C = std::move(B);      // move assignment (used to leak)
        unsigned char r, g, b, a;
        C.GetPixel(3, 4, r, g, b, a);
        CHECK(r == 10 && g == 20 && b == 30 && a == 40, "pixel round trip");
        C.GetPixel(0, 0, r, g, b, a);
        CHECK(a == 255, "alpha must be initialized to opaque");
        CHECK(C.Export(Out.string()), "PNG export");
    }
    ifs::Image D(Out.string());
    CHECK(D.GetWidth() == 64 && D.GetHeight() == 32 && D.GetNumChannels() == 4, "PNG import");
    std::error_code ec;
    fs::remove(Out, ec);
}

} // anonymous namespace


int main(int argc, char** argv)
{
    const std::map<std::string, std::function<void()>> Tests = {
        { "mesh", TestMesh },
        { "geodesics", TestGeodesics },
        { "walk", TestWalk },
        { "traversal", TestTraversal },
        { "image", TestImage },
    };
    std::string Which = argc > 1 ? argv[1] : "all";
    bool Ran = false;
    for (const auto& [Name, Fn] : Tests)
    {
        if (Which != "all" && Which != Name)
            continue;
        Ran = true;
        std::cout << "[" << Name << "]" << std::endl;
        try
        {
            Fn();
        }
        catch (const std::exception& e)
        {
            ++g_Failures;
            std::cerr << "  FAILED with exception: " << e.what() << std::endl;
        }
    }
    if (!Ran)
    {
        std::cerr << "Unknown test " << Which << std::endl;
        return 2;
    }
    std::cout << (g_Failures == 0 ? "All checks passed." : "Some checks FAILED.") << std::endl;
    return g_Failures == 0 ? 0 : 1;
}

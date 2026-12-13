/**
 * @file        geodesics.hpp
 *
 * @brief       Geodesic distance and log-map direction solvers.
 *
 * @details     Every solver produces, for a source triangle, the geodesic distance
 *              of each vertex from the triangle's barycenter and the unit direction,
 *              expressed in the source triangle's tangent frame, along which the
 *              geodesic leaves the source to reach the vertex. Together they define
 *              a discrete logarithmic map centered at the source.
 *
 *              - EXACT uses the MMP/Surazhsky exact polyhedral geodesics (slow, exact).
 *              - HEAT uses the heat method (Crane et al. 2013), whose factorizations
 *                are shared among all the sources of a solver.
 *              - FAST_MARCHING uses the fast marching method on triangle meshes
 *                (Kimmel and Sethian 1998).
 *
 *              For the approximate methods, directions are obtained by propagating the
 *              initial directions outward along the characteristics of the distance
 *              field (semi-Lagrangian upwind interpolation), since a geodesic keeps
 *              its starting direction all the way to its endpoint.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include <ifs/3d/mesh.hpp>

#include <Eigen/Sparse>

#include <memory>
#include <string>
#include <vector>


namespace ifs
{

enum class GeodesicMethod
{
    EXACT,
    HEAT,
    FAST_MARCHING
};

// Parses "exact", "heat", "fmm"/"fast_marching" (case insensitive).
// Throws std::invalid_argument on unknown names.
GeodesicMethod ParseGeodesicMethod(const std::string& Name);
std::string ToString(GeodesicMethod Method);


// Orthonormal tangent frame of a triangle: rows are (e1, e2, n), with e1 along edge 01.
Eigen::Matrix3d TriangleFrame(const ifs::Mesh& M, int Tri);


class GeodesicSolver
{
private:
    const ifs::Mesh& m_Mesh;
    GeodesicMethod m_Method;

    // Heat method data (shared by all sources)
    struct HeatData;
    std::shared_ptr<const HeatData> m_Heat;

    void SolveExact(int SourceTri, Eigen::VectorXd& D, Eigen::MatrixXd& Dir) const;
    void SolveHeat(int SourceTri, Eigen::VectorXd& D) const;
    void SolveFastMarching(int SourceTri, Eigen::VectorXd& D, Eigen::MatrixXd& Dir) const;

public:
    /**
     * @param M             The mesh. Must outlive the solver.
     * @param Method        Which algorithm to use.
     * @param HeatTimeScale Heat method only: diffusion time is HeatTimeScale * h^2,
     *                      with h the mean edge length. Larger values give smoother
     *                      (but less accurate) distances.
     */
    GeodesicSolver(const ifs::Mesh& M,
                   GeodesicMethod Method = GeodesicMethod::EXACT,
                   double HeatTimeScale = 1.0);

    const ifs::Mesh& GetMesh() const { return m_Mesh; }
    GeodesicMethod GetMethod() const { return m_Method; }

    /**
     * Computes the discrete log map centered at the barycenter of SourceTri.
     * Thread safe: multiple sources can be solved concurrently.
     *
     * @param SourceTri Source triangle.
     * @param D         #V geodesic distances.
     * @param Dir       #V x 2 unit directions in the source frame (see TriangleFrame).
     */
    void Solve(int SourceTri, Eigen::VectorXd& D, Eigen::MatrixXd& Dir) const;
};


/**
 * Given any (approximate) distance field from the barycenter of SourceTri,
 * computes the initial direction of the geodesic reaching every vertex,
 * expressed in the source frame. Exposed for testing and reuse.
 */
void PropagateLogMapDirections(const ifs::Mesh& M,
                               int SourceTri,
                               const Eigen::VectorXd& D,
                               Eigen::MatrixXd& Dir);

/**
 * Initializes Dir (#V x 2, zeros) and sets the directions of the vertices connected
 * to the source within SeedRadius (default: 3 mean edge lengths) by projection onto the
 * source tangent plane. Done flags the vertices that received a direction.
 */
void SeedLogMapDirections(const ifs::Mesh& M,
                          int SourceTri,
                          const Eigen::VectorXd& D,
                          Eigen::MatrixXd& Dir,
                          std::vector<char>& Done,
                          double SeedRadius = -1.0);

} // namespace ifs

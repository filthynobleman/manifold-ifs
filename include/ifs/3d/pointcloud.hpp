/**
 * @file        pointcloud.hpp
 *
 * @brief       Export of particle positions as point clouds.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include <ifs/3d/simulation3d.hpp>

#include <string>


namespace ifs
{

// Whether the extension of Path is a supported point cloud format (.ply, .obj, .xyz)
bool IsPointCloudFormat(const std::string& Path);

/**
 * Writes the current particle positions. The format follows the extension:
 * - .ply  binary PLY with float x, y, z, plus the triangle index (int "face") and the
 *         barycentric coordinates (float "b0", "b1", "b2") of every particle;
 * - .obj  one "v x y z" line per particle;
 * - .xyz  one "x y z" line per particle.
 * Throws std::runtime_error on failure.
 */
void ExportPointCloud(const std::string& Path, const ifs::Simulation3D& Sim);

} // namespace ifs

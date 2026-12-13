/**
 * @file        io.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#include <Eigen/Dense>

#include <string>

namespace ifs
{

bool WritePointCloud(const std::string& Filename,
                     const Eigen::MatrixXd& Points);

bool WriteTrajectory(const std::string& Filename,
                     const Eigen::MatrixXd& Points,
                     bool Loop = false);

bool WriteDirection(const std::string& Filename,
                    const Eigen::MatrixXd& Points,
                    const Eigen::MatrixXd& Dirs);
    
} // namespace ifs

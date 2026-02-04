/**
 * @file        simulation3d.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-04
 */
#pragma once

#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/particle.hpp>


namespace ifs
{
    
class Simulation3D
{
private:
    const ifs::IFS3D& m_Sys;
    std::vector<ifs::Particle> m_Parts;
    Eigen::Vector<unsigned int, Eigen::Dynamic> m_States;

public:
    Simulation3D(const ifs::IFS3D& Sys,
                 int NumParticles,
                 int Seed = 0);
    Simulation3D(const ifs::Simulation3D& Sim);
    Simulation3D(ifs::Simulation3D&& Sim);
    ~Simulation3D();

    Eigen::MatrixXd GetPositions() const;

    void ApplyStep();
    void ApplySteps(int NSteps);
};

} // namespace ifs

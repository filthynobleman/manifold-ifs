/**
 * @file        simulation2d.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#include <ifs/2d/ifs2d.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/utils/utils.hpp>

namespace ifs
{
    
class Simulation2D
{
private:
    const ifs::IFS2D& m_Sys;
    Eigen::MatrixXd m_Pos;
    Eigen::Vector<unsigned int, Eigen::Dynamic> m_States;
    ifs::SimulationType m_SimType;

public:
    Simulation2D(const ifs::IFS2D& System,
                 int NumParticles,
                 ifs::SimulationType SimType,
                 int Seed = 0);
    Simulation2D(const ifs::Simulation2D& Sim);
    Simulation2D(ifs::Simulation2D&& Sim);
    ~Simulation2D();

    const Eigen::MatrixXd& GetPositions() const;

    void ApplyStep();
    void ApplySteps(int NumSteps);

    ifs::Image AsImage(int Size) const;
};

} // namespace ifs

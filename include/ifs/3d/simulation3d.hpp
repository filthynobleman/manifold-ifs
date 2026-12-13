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

#include <ifs/utils/utils.hpp>

#include <array>
#include <vector>


namespace ifs
{

class Simulation3D
{
public:
    // Number of movements ended with each ifs::MoveStatus (indexed by its value)
    using MoveStats = std::array<long long, 5>;

private:
    const ifs::IFS3D& m_Sys;
    std::vector<ifs::Particle> m_Parts;
    std::vector<Eigen::Vector<unsigned int, Eigen::Dynamic>> m_States;
    ifs::SimulationType m_SimType;
    // Number of steps applied so far (rules depending on history need it)
    long long m_Step;
    MoveStats m_Stats;

public:
    Simulation3D(const ifs::IFS3D& Sys,
                 int NumParticles,
                 ifs::SimulationType SimType,
                 int Seed = 0);
    Simulation3D(const ifs::Simulation3D& Sim) = default;
    Simulation3D(ifs::Simulation3D&& Sim) = default;
    ~Simulation3D() = default;

    int NumParticles() const { return (int)m_Parts.size(); }
    const ifs::Particle& GetParticle(int i) const { return m_Parts[i]; }
    const ifs::IFS3D& GetSystem() const { return m_Sys; }
    long long NumStepsApplied() const { return m_Step; }

    Eigen::MatrixXd GetPositions() const;
    Eigen::MatrixXd GetBaryCoords() const;
    Eigen::VectorXi GetTriangles() const;

    void ApplyStep();
    void ApplySteps(int NSteps);

    // Statistics of the movements performed so far
    const MoveStats& GetMoveStats() const { return m_Stats; }
    long long NumIrregularMoves() const;
};

} // namespace ifs

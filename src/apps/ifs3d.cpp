/**
 * @file        ifs3d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-03
 */
#include <ifs/3d/particle.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/utils/utils.hpp>
#include <ifs/utils/io.hpp>


#include <iostream>
#include <fstream>

int main(int argc, const char* const argv[])
{

    ifs::Mesh M("../samples/meshes/pocket.obj");
    ifs::IFS3D Sys(M, 11231);
    int n = 2;
    Sys.SetDisplacers(n);

    ifs::Simulation3D Sim(Sys, 100);
    Sim.ApplySteps(10);

    ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    

    // ifs::Particle P(11231, M);

    // Eigen::MatrixXd Pts;
    // Pts.resize(10000, 3);
    // Pts.row(0) = P.Position3D(M);
    // double D = 10.0;
    // int i = 1;
    // while (D > 0)
    // {
    //     D -= P.MoveUntilEdge({ 1.0, 0.0, 0.0 }, D, M);
    //     Pts.row(i++) = P.Position3D(M);
    //     // std::cout << D << std::endl;
    // }
    // Pts.conservativeResize(i, 3);
    // D = 0.0;
    // for (int j = 1; j < i; ++j)
    //     D += (Pts.row(j) - Pts.row(j - 1)).norm();
    // std::cout << D << std::endl;

    // ifs::WriteTrajectory("./trajectory.obj", Pts);



    return EXIT_SUCCESS;
}
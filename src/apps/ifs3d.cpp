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

    // ifs::Mesh M("../samples/meshes/pocket.obj");
    // Eigen::VectorXi Attractors(3);
    // Attractors[0] = 11798;
    // Attractors[1] = 4949;
    // Attractors[2] = 675;
    // ifs::IFS3D Sys(M, 11231, Attractors);
    // int n = 3;

    // ifs::Simulation3D Sim(Sys, 100000);
    // try
    // {
    //     Sim.ApplySteps(10000);
    // }
    // catch(std::exception& e)
    // {
    //     std::cerr << e.what() << std::endl;
    // }

    // ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    // ifs::Mesh M("../samples/meshes/icosphere.obj");
    // Eigen::VectorXi Attractors(3);
    // Attractors[0] = 9294;
    // Attractors[1] = 4228;
    // Attractors[2] = 14599;
    // ifs::IFS3D Sys(M, 4877, Attractors);
    // int n = 3;

    // ifs::Simulation3D Sim(Sys, 100000);
    // try
    // {
    //     Sim.ApplySteps(1000);
    // }
    // catch(std::exception& e)
    // {
    //     std::cerr << e.what() << std::endl;
    // }

    // ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    // ifs::Mesh M("../samples/meshes/icosphere.obj");
    // Eigen::VectorXi Attractors(5);
    // Attractors[0] = 3157;
    // Attractors[1] = 3934;
    // Attractors[2] = 8620;
    // Attractors[3] = 13607;
    // Attractors[4] = 4927;
    // ifs::IFS3D Sys(M, 3862, 5, 1);
    // int n = 3;

    // ifs::Simulation3D Sim(Sys, 100000);
    // try
    // {
    //     Sim.ApplySteps(1000);
    // }
    // catch(std::exception& e)
    // {
    //     std::cerr << e.what() << std::endl;
    // }

    // ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    ifs::Mesh M("../samples/meshes/cats.obj");
    ifs::IFS3D Sys(M, 4622, 5, 3);
    int n = 3;

    ifs::Simulation3D Sim(Sys, 100000);
    try
    {
        Sim.ApplySteps(1000);
    }
    catch(std::exception& e)
    {
        std::cerr << e.what() << std::endl;
    }

    ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    // ifs::Mesh M("../samples/meshes/goyle.obj");
    // ifs::IFS3D Sys(M, 622, 3, 1);
    // int n = 3;

    // ifs::Simulation3D Sim(Sys, 100000);
    // try
    // {
    //     Sim.ApplySteps(1000);
    // }
    // catch(std::exception& e)
    // {
    //     std::cerr << e.what() << std::endl;
    // }

    // ifs::WritePointCloud("./sierpinski3d.obj", Sim.GetPositions());

    

    // ifs::Particle P(11231, M);

    // Eigen::MatrixXd Pts;
    // Pts.resize(10000, 3);
    // Pts.row(0) = P.Position3D(M);
    // const double DD = 2.0;
    // int i = 1;
    // size_t State = 0;
    // for (int k = 0; k < 10; ++k)
    // {
    //     double D = DD;
    //     Eigen::Vector3d Direction{ 1.0, 0.0, 0.0 };
    //     State = ifs::RandHash(State);
    //     Direction *= ((State & 1) == 1) ? 1 : -1;
    //     while (D > 0)
    //     {
    //         D -= P.MoveUntilEdge(Direction, D, M);
    //         Pts.row(i++) = P.Position3D(M);
    //     }
    // }
    // Pts.conservativeResize(i, 3);
    // double D = 0.0;
    // for (int j = 1; j < i; ++j)
    //     D += (Pts.row(j) - Pts.row(j - 1)).norm();
    // std::cout << D << std::endl;

    // ifs::WriteTrajectory("./trajectory.obj", Pts);



    return EXIT_SUCCESS;
}
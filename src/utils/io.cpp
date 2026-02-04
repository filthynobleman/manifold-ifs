/**
 * @file        io.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#include <ifs/utils/io.hpp>

#include <fstream>
#include <sstream>

bool ifs::WritePointCloud(const std::string &Filename, 
                          const Eigen::MatrixXd &Points)
{
    if (Points.cols() > 3)
        return false;

    std::ofstream Stream;
    Stream.open(Filename);
    if (!Stream.is_open())
        return false;

    Stream << "o " << Filename.substr(0, Filename.rfind(".")) << '\n';
    for (int i = 0; i < Points.rows(); ++i)
    {
        Stream << "v ";
        for (int j = 0; j < Points.cols(); ++j)
            Stream << Points(i, j) << ' ';
        for (int j = Points.cols(); j < 3; ++j)
            Stream << "0 ";
        Stream << "\n";
    }
    
    Stream.close();

    return true;
}

bool ifs::WriteTrajectory(const std::string &Filename, 
                          const Eigen::MatrixXd &Points, 
                          bool Loop)
{
    if (Points.cols() > 3)
        return false;

    std::ofstream Stream;
    Stream.open(Filename);
    if (!Stream.is_open())
        return false;

    Stream << "o " << Filename.substr(0, Filename.rfind(".")) << '\n';
    for (int i = 0; i < Points.rows(); ++i)
    {
        Stream << "v ";
        for (int j = 0; j < Points.cols(); ++j)
            Stream << Points(i, j) << ' ';
        for (int j = Points.cols(); j < 3; ++j)
            Stream << "0 ";
        Stream << "\n";
    }

    for (int i = 0; i < Points.rows(); ++i)
        Stream << "l " << (i + 1) << ' ' << (i + 2) << '\n';
    if (Loop)
        Stream << "l " << Points.rows() << " 1\n";
    
    Stream.close();

    return true;
}

bool ifs::WriteDirection(const std::string &Filename, 
                         const Eigen::MatrixXd &Points, 
                         const Eigen::MatrixXd &Dirs)
{
    if (Points.cols() > 3)
        return false;
    if (Dirs.cols() > 3)
        return false;

    std::ofstream Stream;
    Stream.open(Filename);
    if (!Stream.is_open())
        return false;

    Stream << "o " << Filename.substr(0, Filename.rfind(".")) << '\n';
    for (int i = 0; i < Points.rows(); ++i)
    {
        Stream << "v ";
        for (int j = 0; j < Points.cols(); ++j)
            Stream << Points(i, j) << ' ';
        for (int j = Points.cols(); j < 3; ++j)
            Stream << "0 ";
        Stream << "\n";

        Stream << "v ";
        for (int j = 0; j < Dirs.cols(); ++j)
            Stream << Points(i, j) + Dirs(i, j) << ' ';
        for (int j = Dirs.cols(); j < 3; ++j)
            Stream << "0 ";
        Stream << "\n";
    }

    for (int i = 0; i < Points.rows(); ++i)
        Stream << "l " << (2 * i + 1) << ' ' << (2 * i + 2) << '\n';
    
    Stream.close();

    return true;
}
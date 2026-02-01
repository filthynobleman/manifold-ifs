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
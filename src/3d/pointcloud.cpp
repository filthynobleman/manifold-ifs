/**
 * @file        pointcloud.cpp
 *
 * @brief       Export of particle positions as point clouds.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/3d/pointcloud.hpp>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace fs = std::filesystem;


namespace
{

std::string Extension(const std::string& Path)
{
    std::string e = fs::u8path(Path).extension().u8string();
    std::transform(e.begin(), e.end(), e.begin(), [] (unsigned char c) { return (char)std::tolower(c); });
    return e;
}

bool LittleEndian()
{
    const uint16_t x = 1;
    unsigned char c;
    std::memcpy(&c, &x, 1);
    return c == 1;
}

template <typename T>
void Put(std::vector<char>& Buf, T Value)
{
    char b[sizeof(T)];
    std::memcpy(b, &Value, sizeof(T));
    if (!LittleEndian())
        std::reverse(b, b + sizeof(T));
    Buf.insert(Buf.end(), b, b + sizeof(T));
}

} // anonymous namespace


bool ifs::IsPointCloudFormat(const std::string& Path)
{
    const std::string e = Extension(Path);
    return e == ".ply" || e == ".obj" || e == ".xyz";
}


void ifs::ExportPointCloud(const std::string& Path, const ifs::Simulation3D& Sim)
{
    const std::string Ext = Extension(Path);
    if (!IsPointCloudFormat(Path))
        throw std::runtime_error("Unsupported point cloud format '" + Ext + "' for " + Path +
                                 " (use .ply, .obj or .xyz).");

    const Eigen::MatrixXd P = Sim.GetPositions();
    const long long N = P.rows();
    std::ofstream Out(fs::u8path(Path), std::ios::binary);
    if (!Out.is_open())
        throw std::runtime_error("Cannot write " + Path + '.');

    if (Ext == ".ply")
    {
        Out << "ply\nformat binary_little_endian 1.0\n"
            << "comment particles of a distance-based IFS on a surface\n"
            << "element vertex " << N << "\n"
            << "property float x\nproperty float y\nproperty float z\n"
            << "property int face\n"
            << "property float b0\nproperty float b1\nproperty float b2\n"
            << "end_header\n";
        std::vector<char> Buf;
        Buf.reserve((size_t)N * 28);
        for (long long i = 0; i < N; ++i)
        {
            const ifs::Particle& Pi = Sim.GetParticle((int)i);
            Put<float>(Buf, (float)P(i, 0));
            Put<float>(Buf, (float)P(i, 1));
            Put<float>(Buf, (float)P(i, 2));
            Put<int32_t>(Buf, (int32_t)Pi.GetTriangle());
            for (int k = 0; k < 3; ++k)
                Put<float>(Buf, (float)Pi.Position()[k]);
        }
        Out.write(Buf.data(), (std::streamsize)Buf.size());
    }
    else
    {
        const char* Prefix = (Ext == ".obj") ? "v " : "";
        Out.precision(9);
        for (long long i = 0; i < N; ++i)
            Out << Prefix << P(i, 0) << ' ' << P(i, 1) << ' ' << P(i, 2) << '\n';
    }
    if (!Out)
        throw std::runtime_error("Cannot write " + Path + '.');
}

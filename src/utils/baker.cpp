/**
 * @file        baker.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-03-25
 */
#include <ifs/utils/baker.hpp>

#include <igl/barycentric_coordinates.h>

// ifs::Image ifs::BakeSimulationTexture(const ifs::Mesh &M, 
//                                       const ifs::Simulation3D &Sim, 
//                                       double Decay, 
//                                       size_t TexSize)
// {
//     ifs::Image Img(TexSize, TexSize, 1);

//     Eigen::MatrixXd UV = ((TexSize - 1.0) * M.UVCoords()).unaryExpr([](double d) { return std::round(d); });
//     const Eigen::MatrixXi& TUV = M.UVTris();

//     Eigen::MatrixXd Parts = Sim.GetPositions();
//     Eigen::VectorXi PartsTris = Sim.GetTriangles();

//     std::map<int, std::vector<int>> TriParts;
//     for (int i = 0; i < PartsTris.rows(); ++i)
//     {
//         if (TriParts.find(PartsTris[i]) == TriParts.end())
//         TriParts.emplace(PartsTris[i], std::vector<int>());
//         TriParts[PartsTris[i]].push_back(i);
//     }
    
//     std::map<int, std::vector<int>> _TriParts = TriParts;
//     for (int i = 0; i < M.NumTriangles(); ++i)
//     {
//         if (TriParts.find(i) == TriParts.end())
//             continue;
//         for (int jj = 0; jj < 3; ++jj)
//         {
//             int j = M.TriTriAdj(i, jj);
//             if (TriParts.find(j) == TriParts.end())
//                 continue;

//             TriParts[i].insert(TriParts[i].end(), _TriParts[j].begin(), _TriParts[j].end());
//         }
//     }

//     for (auto it : TriParts)
//     {
//         int t = it.first;

//         // Get the bounding box of the UV triangle
//         Eigen::RowVector2d a, b, c;
//         a = UV.row(TUV(t, 0));
//         b = UV.row(TUV(t, 1));
//         c = UV.row(TUV(t, 2));
//         Eigen::Vector4i BBox{ (int)std::min(a[0], std::min(b[0], c[0])),
//                               (int)std::min(a[1], std::min(b[1], c[1])),
//                               (int)std::max(a[0], std::max(b[0], c[0])),
//                               (int)std::max(a[1], std::max(b[1], c[1])) };
//         // Allow some margin
//         BBox[0] = std::max(0, BBox[0] - 1);
//         BBox[1] = std::max(0, BBox[1] - 1);
//         BBox[2] = std::min((int)(TexSize - 1), BBox[2] + 1);
//         BBox[3] = std::min((int)(TexSize - 1), BBox[3] + 1);

//         // Iterate over the pixels
//         #pragma omp parallel for
//         for (int y = BBox[1]; y <= BBox[3]; ++y)
//         {
//             for (int x = BBox[0]; x <= BBox[2]; ++x)
//             {
//                 Eigen::RowVector2d uv(x, y);
//                 Eigen::RowVector3d L;
//                 igl::barycentric_coordinates(uv, a, b, c, L);
//                 // Check if inside, with reasonable tolerance
//                 if ((L.array() < -1e-6).any() || (L.array() > (1 + 1e-6)).any())
//                     continue;
                
//                 // Get 3D position by barycentric interpolation
//                 Eigen::RowVector3d p;
//                 p.setZero();
//                 for (int j = 0; j < 3; ++j)
//                     p += L[j] * M.Vertex(M.Triangles(t, j));
                
//                 // Check for closest particle
//                 double CurD = std::numeric_limits<double>::infinity();
//                 for (int j : it.second)
//                     CurD = std::min(CurD, (p - Parts.row(j)).squaredNorm());
//                 CurD = std::sqrt(CurD);

//                 if (CurD > Decay)
//                     continue;
                
//                 double Value = (Decay - CurD) / Decay;
//                 // unsigned char OldValue;
//                 // Img.GetPixel(x, y, OldValue);
//                 // Value += OldValue / 255.0;
//                 // Value = std::min(Value, 1.0);
//                 Img.SetPixel(x, y, std::floor(255 * Value));
//             }
//         }
//     }

//     return Img;
// }

ifs::Image ifs::BakeSimulationTexture(const ifs::Mesh &M, 
                                      const ifs::Simulation3D &Sim, 
                                      double Decay, 
                                      size_t TexSize)
{
    ifs::Image Img(TexSize, TexSize, 1);

    Eigen::MatrixXd UV = ((TexSize - 1.0) * M.UVCoords()).unaryExpr([](double d) { return std::round(d); });
    const Eigen::MatrixXi& TUV = M.UVTris();

    Eigen::MatrixXd Parts = Sim.GetBaryCoords();
    Eigen::VectorXi PartsTris = Sim.GetTriangles();

    for (int i = 0; i < Parts.rows(); ++i)
    {
        Eigen::Vector2d a = UV.row(TUV(PartsTris[i], 0));
        Eigen::Vector2d b = UV.row(TUV(PartsTris[i], 1));
        Eigen::Vector2d c = UV.row(TUV(PartsTris[i], 2));
        Eigen::Vector2d uv = Parts(i, 0) * a + Parts(i, 1) * b + Parts(i, 2) * c;
        Img.SetPixel(uv.x(), uv.y(), 255);
    }

    return Img;
}
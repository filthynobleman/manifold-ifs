/**
 * @file        ifs3d.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-04
 */
#pragma once

#include <ifs/3d/mesh.hpp>
#include <ifs/3d/expuv.hpp>



namespace ifs
{
    
class IFS3D
{
private:
    const ifs::Mesh& m_Mesh;

    int m_Source;
    std::vector<ifs::ExpMapUV> m_Attractors;
    double m_Attract;

public:
    IFS3D(const ifs::Mesh& M,
          int Source,
          int NumAttractors,
          double Scale,
          double AttrFac);
    IFS3D(const ifs::IFS3D& S);
    IFS3D(ifs::IFS3D&& S);
    ~IFS3D();

    const ifs::Mesh& GetMesh() const;
    int GetSource() const;

    int NumAttractors() const;
    const ifs::ExpMapUV& GetAttractor(int i) const;
    
    double GetAttraction() const;
};

} // namespace ifs

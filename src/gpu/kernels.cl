/**
 * @file        kernels.cl
 *
 * @brief       OpenCL kernels: chaos game steps (2D and on surfaces), texture splatting.
 *
 * @details     Line-by-line ports of the CPU code (src/2d/simulation2d.cpp,
 *              src/3d/simulation3d.cpp, src/3d/particle.cpp, src/utils/baker.cpp),
 *              in double precision, so that both backends follow the same random
 *              sequences and agree up to floating point rounding.
 *
 *              Data layouts (row-major, one record per element):
 *              - T      int[3]     vertex indices of each triangle
 *              - TT     int[3]     triangle across each edge (edge j is opposite vertex j), -1 on boundaries
 *              - EC     int[3]     index of the same edge in the adjacent triangle
 *              - ES     char[3]    whether the shared edge keeps its direction across triangles
 *              - EL     double[3]  edge lengths
 *              - J      double[9]  3D position = J * barycentric coordinates
 *              - BG     double[9]  rows: gradients of the barycentric coordinates
 *              Per attractor a (maps are stored one after another):
 *              - D      double     distance of each vertex, at [a * NV + v]
 *              - UV     double[2]  log map coordinates of each vertex, at [a * NV + v]
 *              - U2B    double[6]  3x2 map from UV to barycentric displacements, at [a * NF + t]
 *              - VA     char       whether the UV triangle is a faithful image, at [a * NF + t]
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma OPENCL EXTENSION cl_khr_fp64 : enable

// Simulation types (ifs::SimulationType)
#define SIM_REGULAR         0
#define SIM_NO_DUPLICATE    1
#define SIM_AVOID_NEIGHBOR  2
#define SIM_AVOID_OPPOSITE  3

// Movement outcomes (ifs::MoveStatus)
#define MOVE_OK             0
#define MOVE_BOUNDARY       1
#define MOVE_STUCK          2
#define MOVE_DEGENERATE     3
#define MOVE_ITER_LIMIT     4


uint RandHash(uint State)
{
    State ^= 2747636419u;
    State *= 2654435769u;
    State ^= State >> 16;
    State *= 2654435769u;
    State ^= State >> 16;
    State *= 2654435769u;
    return State;
}


// ------------------------------------------------------------------------------- 2D

kernel void Sim2DSteps(global double* Pos,          // 2 per particle
                       global uint* States,
                       global const double* Disp,   // 2 per displacer
                       const int NParts,
                       const int NDisp,
                       const int SimType,
                       const double Attraction,
                       const int NumSteps)
{
    const int i = get_global_id(0);
    if (i >= NParts)
        return;
    double x = Pos[2 * i], y = Pos[2 * i + 1];
    uint S = States[i];
    const uint N = (uint)NDisp;
    for (int k = 0; k < NumSteps; ++k)
    {
        const int PrevAttr = (int)(S % N);
        uint State = S;
        int Attr = PrevAttr;
        if (SimType == SIM_NO_DUPLICATE && k > 0)
        {
            do
            {
                State = RandHash(State);
                Attr = (int)(State % N);
            } while (Attr == PrevAttr);
        }
        else if (SimType == SIM_AVOID_OPPOSITE && k > 0)
        {
            do
            {
                State = RandHash(State);
                Attr = (int)(State % N);
            } while ((Attr + NDisp / 2) % NDisp == PrevAttr);
        }
        else
        {
            State = RandHash(State);
            Attr = (int)(State % N);
        }
        S = State;
        x *= Attraction;
        y *= Attraction;
        x += (1 - Attraction) * Disp[2 * Attr];
        y += (1 - Attraction) * Disp[2 * Attr + 1];
    }
    Pos[2 * i] = x;
    Pos[2 * i + 1] = y;
    States[i] = S;
}


// ------------------------------------------------------------------------------- 3D

typedef struct
{
    global const int* T;
    global const int* TT;
    global const int* EC;
    global const char* ES;
    global const double* EL;
    global const double* BG;
    int NF;
} MeshData;

typedef struct
{
    global const double* D;
    global const double* UV;
    global const double* U2B;
    global const char* VA;
} MapData;


// Projects barycentric coordinates back onto the simplex after floating point drift
void Sanitize(double* p)
{
    for (int j = 0; j < 3; ++j)
        p[j] = fmax(p[j], 0.0);
    const double s = p[0] + p[1] + p[2];
    if (s > 0.0 && isfinite(s))
    {
        for (int j = 0; j < 3; ++j)
            p[j] /= s;
    }
    else
    {
        for (int j = 0; j < 3; ++j)
            p[j] = 1.0 / 3.0;
    }
}

double MapDistanceAt(const MapData* Map, const MeshData* M, int t, const double* p)
{
    return p[0] * Map->D[M->T[3 * t]] + p[1] * Map->D[M->T[3 * t + 1]] + p[2] * Map->D[M->T[3 * t + 2]];
}

void MapUVAt(const MapData* Map, const MeshData* M, int t, const double* p, double* uv)
{
    uv[0] = 0.0;
    uv[1] = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        const int v = M->T[3 * t + j];
        uv[0] += p[j] * Map->UV[2 * v];
        uv[1] += p[j] * Map->UV[2 * v + 1];
    }
}

// Gradient of the piecewise linear distance on triangle t, in 3D
void MapGrad3D(const MapData* Map, const MeshData* M, int t, double* g)
{
    double d[3];
    for (int j = 0; j < 3; ++j)
        d[j] = Map->D[M->T[3 * t + j]];
    for (int c = 0; c < 3; ++c)
        g[c] = M->BG[9 * t + c] * d[0] + M->BG[9 * t + 3 + c] * d[1] + M->BG[9 * t + 6 + c] * d[2];
}

void CrossEdge(int* Tri, double* Pos, int e, const MeshData* M)
{
    const int t = *Tri;
    const int Next = M->TT[3 * t + e];
    const int ee = M->EC[3 * t + e];
    const double pa = Pos[(e + 1) % 3];
    const double pb = Pos[(e + 2) % 3];
    double NewPos[3];
    NewPos[ee] = 0.0;
    if (M->ES[3 * t + e])
    {
        // Inconsistent orientation: the shared edge keeps its direction
        NewPos[(ee + 1) % 3] = pa;
        NewPos[(ee + 2) % 3] = pb;
    }
    else
    {
        // Coherent orientation: the shared edge is traversed backward
        NewPos[(ee + 1) % 3] = pb;
        NewPos[(ee + 2) % 3] = pa;
    }
    for (int j = 0; j < 3; ++j)
        Pos[j] = NewPos[j];
    Sanitize(Pos);
    *Tri = Next;
}

// Radial movement toward the center of the map (see ifs::Particle::Walk with Radial = true)
int WalkRadial(int* Tri, double* Pos, double Distance, const MapData* Map, const MeshData* M)
{
    if (!(Distance > 0.0) || !isfinite(Distance))
        return MOVE_OK;

    // Generous cap: a geodesic never crosses the same triangle many times
    const long MaxSteps = 4L * M->NF + 1024;

    double Remaining = Distance;
    int EnteredEdge = -1;
    int ZeroSteps = 0;
    bool Force3D = false;
    bool Slide = false;
    int SlideEdge = -1;

    for (long Step = 0; Step < MaxSteps; ++Step)
    {
        const int t = *Tri;

        double Vel[3] = { 0.0, 0.0, 0.0 };
        double DirUV[2];
        {
            double uv[2];
            MapUVAt(Map, M, t, Pos, uv);
            const double n = sqrt(uv[0] * uv[0] + uv[1] * uv[1]);
            // Already at the center of the map
            if (!(n > 1e-14 * M->EL[3 * t]))
                return MOVE_OK;
            DirUV[0] = -uv[0] / n;
            DirUV[1] = -uv[1] / n;
        }

        // Radial directions are only consistent on faithful triangles
        const bool UseUV = !Force3D && Map->VA[t];
        if (Slide)
        {
            // Move along the edge toward the endpoint with lower distance
            const int ia = (SlideEdge + 1) % 3;
            const int ib = (SlideEdge + 2) % 3;
            const double Da = Map->D[M->T[3 * t + ia]];
            const double Db = Map->D[M->T[3 * t + ib]];
            if (Da == Db)
                return MOVE_STUCK;
            const int To = (Db < Da) ? ib : ia;
            const int From = To == ib ? ia : ib;
            const double Len = M->EL[3 * t + SlideEdge];
            if (!(Len > 0.0))
                return MOVE_DEGENERATE;
            Vel[To] = 1.0 / Len;
            Vel[From] = -1.0 / Len;
        }
        else if (UseUV)
        {
            global const double* A = Map->U2B + 6 * t;
            for (int r = 0; r < 3; ++r)
                Vel[r] = A[2 * r] * DirUV[0] + A[2 * r + 1] * DirUV[1];
        }
        else
        {
            // The log map folds here: follow the distance field on the 3D triangle
            double g[3];
            MapGrad3D(Map, M, t, g);
            const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            if (gn > 0.0 && isfinite(gn))
            {
                double w[3] = { -g[0] / gn, -g[1] / gn, -g[2] / gn };
                for (int r = 0; r < 3; ++r)
                    Vel[r] = M->BG[9 * t + 3 * r] * w[0] + M->BG[9 * t + 3 * r + 1] * w[1] + M->BG[9 * t + 3 * r + 2] * w[2];
            }
        }
        // Barycentric velocities must sum to zero
        {
            const double Mean = (Vel[0] + Vel[1] + Vel[2]) / 3.0;
            for (int j = 0; j < 3; ++j)
                Vel[j] -= Mean;
        }

        // Find the edge with the closest intersection: Pos + s * Vel has a zero entry
        const double VelScale = fmax(fabs(Vel[0]), fmax(fabs(Vel[1]), fabs(Vel[2])));
        if (!(VelScale > 0.0) || !isfinite(VelScale))
            return MOVE_DEGENERATE;
        int e = -1;
        double s = INFINITY;
        for (int j = 0; j < 3; ++j)
        {
            if (Vel[j] >= -1e-12 * VelScale)
                continue;
            const double sj = fmax(0.0, Pos[j]) / -Vel[j];
            if (sj < s)
            {
                s = sj;
                e = j;
            }
        }
        if (e < 0)
            return MOVE_DEGENERATE;

        // The movement ends inside this triangle
        if (Remaining <= s)
        {
            for (int j = 0; j < 3; ++j)
                Pos[j] += Remaining * Vel[j];
            Sanitize(Pos);
            return MOVE_OK;
        }

        // Bouncing back through the entered edge: retry along the 3D field, then slide
        const bool Zero = s <= 1e-12 * M->EL[3 * t + e];
        if (Zero && e == EnteredEdge)
        {
            double g[3];
            MapGrad3D(Map, M, t, g);
            if (!Force3D && (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) > 0.0)
            {
                Force3D = true;
                continue;
            }
            if (!Slide)
            {
                Slide = true;
                SlideEdge = e;
                continue;
            }
            return MOVE_STUCK;
        }

        // Move onto the edge
        for (int j = 0; j < 3; ++j)
            Pos[j] += s * Vel[j];
        Pos[e] = 0.0;
        Sanitize(Pos);
        Remaining -= s;

        if (Zero)
        {
            if (++ZeroSteps > 64)
                return MOVE_STUCK;
        }
        else
        {
            ZeroSteps = 0;
            Force3D = false;
            Slide = false;
        }

        // Boundary (or non-manifold) edge: stay on it
        if (M->TT[3 * t + e] < 0)
            return MOVE_BOUNDARY;

        Slide = false;
        EnteredEdge = M->EC[3 * t + e];
        CrossEdge(Tri, Pos, e, M);
    }

    return MOVE_ITER_LIMIT;
}


kernel void Sim3DStep(global int* PTri,             // triangle of each particle
                      global double* PPos,          // 3 barycentric coordinates per particle
                      global uint* States0,
                      global uint* States1,
                      global uint* Irregular,       // counts of the statuses other than OK
                      const int NParts,
                      const int NAttr,
                      const int SimType,
                      const long Step,
                      const double Contraction,
                      global const int* T,
                      global const int* TT,
                      global const int* EC,
                      global const char* ES,
                      global const double* EL,
                      global const double* BG,
                      const int NV,
                      const int NF,
                      global const double* D,
                      global const double* UV,
                      global const double* U2B,
                      global const char* VA)
{
    const int i = get_global_id(0);
    if (i >= NParts)
        return;

    // Target attractor for this iteration (as in ifs::Simulation3D::ApplySteps)
    const uint N = (uint)NAttr;
    const long k = Step;
    const int PrevPrevAttr = (int)(States0[i] % N);
    const int PrevAttr = (int)(States1[i] % N);
    uint State = States1[i];
    int Attr = PrevAttr;
    if (SimType == SIM_NO_DUPLICATE && k > 0 && NAttr > 1)
    {
        while (PrevAttr == Attr)
        {
            State = RandHash(State);
            Attr = (int)(State % N);
        }
    }
    else if (SimType == SIM_AVOID_OPPOSITE && k > 0 && NAttr > 1)
    {
        do
        {
            State = RandHash(State);
            Attr = (int)(State % N);
        } while ((Attr + NAttr / 2) % NAttr == PrevAttr);
    }
    else if (SimType == SIM_AVOID_NEIGHBOR && k > 1 && NAttr > 1)
    {
        // As in the CPU implementation, when the last two attractors differ the previous one is repeated
        if (PrevAttr == PrevPrevAttr)
        {
            bool IsNeighbor;
            do
            {
                State = RandHash(State);
                Attr = (int)(State % N);
                IsNeighbor = (Attr + 1) % NAttr == PrevAttr || (PrevAttr + 1) % NAttr == Attr;
            } while (IsNeighbor);
        }
    }
    else
    {
        State = RandHash(State);
        Attr = (int)(State % N);
    }
    States0[i] = (uint)PrevAttr;
    States1[i] = State;

    MeshData M;
    M.T = T; M.TT = TT; M.EC = EC; M.ES = ES; M.EL = EL; M.BG = BG; M.NF = NF;
    MapData Map;
    Map.D = D + (size_t)Attr * NV;
    Map.UV = UV + (size_t)Attr * NV * 2;
    Map.U2B = U2B + (size_t)Attr * NF * 6;
    Map.VA = VA + (size_t)Attr * NF;

    int Tri = PTri[i];
    double Pos[3] = { PPos[3 * i], PPos[3 * i + 1], PPos[3 * i + 2] };
    const double CurD = MapDistanceAt(&Map, &M, Tri, Pos);
    const int Status = WalkRadial(&Tri, Pos, CurD * Contraction, &Map, &M);
    PTri[i] = Tri;
    for (int j = 0; j < 3; ++j)
        PPos[3 * i + j] = Pos[j];
    if (Status != MOVE_OK)
        atomic_inc(&Irregular[Status - 1]);
}


// 3D positions of the particles
kernel void Positions3D(global const int* PTri,
                        global const double* PPos,
                        global const double* J,
                        global double* Out,
                        const int NParts)
{
    const int i = get_global_id(0);
    if (i >= NParts)
        return;
    const int t = PTri[i];
    for (int r = 0; r < 3; ++r)
        Out[3 * i + r] = J[9 * t + 3 * r] * PPos[3 * i] + J[9 * t + 3 * r + 1] * PPos[3 * i + 1] +
                         J[9 * t + 3 * r + 2] * PPos[3 * i + 2];
}


// Marks the texture pixels covered by the particles (see ifs::TextureAccumulator::Splat)
kernel void Splat(global const int* PTri,
                  global const double* PPos,
                  global const int* TUV,            // UV vertex indices of each triangle
                  global const double* PixUV,       // UV coordinates in pixel units
                  global uchar* Buf,
                  const int Size,
                  const int NParts)
{
    const int i = get_global_id(0);
    if (i >= NParts)
        return;
    const int t = PTri[i];
    double u = 0.0, v = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        const int w = TUV[3 * t + j];
        u += PPos[3 * i + j] * PixUV[2 * w];
        v += PPos[3 * i + j] * PixUV[2 * w + 1];
    }
    // Same truncation as the CPU code, never outside the texture
    const int x = min(Size - 1, max(0, (int)u));
    const int y = min(Size - 1, max(0, (int)v));
    // Concurrent writes store the same value: no atomics needed
    Buf[(size_t)y * (size_t)Size + (size_t)x] = (uchar)255;
}

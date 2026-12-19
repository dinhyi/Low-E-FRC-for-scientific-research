#pragma once

#include "Fields.H"
#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include <ablastr/fields/MultiFabRegister.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <string>
#include <type_traits>
#include <vector>

namespace low_e_frc {
    static_assert(AMREX_SPACEDIM == 3 && std::is_same_v<amrex::Real, double> &&
                  std::is_same_v<amrex::ParticleReal, double>, "Low-E FRC requires 3D DP/PDP");

    inline void require (bool condition, std::string const& message)
    {
        if (!condition) { amrex::Abort("Low-E FRC: " + message); }
    }

    // A rank reads one block of cells, in x,y,z order with z fastest.
    // The file stores the lower node/face in each staggered dimension.
    // All ranks share the small field arrays, never the full particle arrays.
    inline void load_fields (std::ifstream& stream, ablastr::fields::MultiFabRegister& fields,
                             int const n, int const block)
    {
        using ablastr::fields::Direction;
        using warpx::fields::FieldType;
        int const s = n / 2;
        int const volume = s*s*80;
        std::vector<double> all(8 * 9 * volume);
        double* local = all.data() + block * 9 * volume;
        require(bool(stream.read(reinterpret_cast<char*>(local), 9 * volume * sizeof(double))),
                "incomplete field section");
        require(std::all_of(local, local + 9*volume, [](double v){return std::isfinite(v);}),
                "non-finite field");
        // The file index is the MPI rank. AMReX may assign mesh boxes in a different order.
        int const result = MPI_Allgather(MPI_IN_PLACE, 0, MPI_DOUBLE, all.data(), 9*volume,
                                         MPI_DOUBLE, amrex::ParallelDescriptor::Communicator());
        require(result == MPI_SUCCESS, "field exchange failed");
        std::array<FieldType,3> const types = {FieldType::Bfield_fp, FieldType::Efield_fp,
                                               FieldType::hybrid_current_fp_external};
        for (int c = 0; c < 9; ++c) {
            auto* mf = fields.get(types[c/3], Direction{c%3}, 0);
            require(mf && mf->nComp() == 1 && mf->boxArray().size() == 8, "expected eight scalar boxes");
            for (amrex::MFIter mfi(*mf, false); mfi.isValid(); ++mfi) {
                auto& fab = (*mf)[mfi];
                auto const& bx = fab.box();
                std::vector<double> host(bx.numPts());
                std::size_t idx = 0;
                // Include duplicated nodes and periodic ghosts on all six faces.
                for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
                    for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                        for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                            int const x = (i+n)%n, y = (j+n)%n, z = (k+160)%160;
                            int const owner = 4*(x/s) + 2*(y/s) + z/80;
                            int const cell = ((x%s)*s + y%s)*80 + z%80;
                            host[idx++] = all[(9*owner + c)*volume + cell];
                        }
                    }
                }
                amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.data(), host.data()+host.size(),
                                 fab.dataPtr(0));
            }
        }
    }

    inline void load_protons (std::ifstream& stream, WarpXParticleContainer& pc, int n, int block)
    {
        using Reals = amrex::Vector<amrex::ParticleReal>;
        int const s = n/2;
        long const count = 64L*s*s*80;
        std::array<Reals,6> data;
        for (auto& component : data) { component.resize(count); }
        amrex::Vector<Reals> attributes(1);
        attributes[0].resize(count);
        double const half_cell = 0.005;
        int const x0 = s*(block/4), y0 = s*((block/2)%2), z0 = 80*(block%2);
        std::vector<double> plane(s*80*8*13);
        long p = 0;
        for (int i = 0; i < s; ++i) {
            require(bool(stream.read(reinterpret_cast<char*>(plane.data()), plane.size()*sizeof(double))),
                    "incomplete particle plane");
            require(std::all_of(plane.begin(), plane.end(), [](double v){return std::isfinite(v);}),
                    "non-finite particle record");
            auto const* record = plane.data();
            for (int j = 0; j < s; ++j) {
                for (int k = 0; k < 80; ++k) {
                    for (int site = 0; site < 8; ++site, record+=13) {
                        require(record[0] >= 0., "weight must be positive");
                        double const x = -0.64 + (2*(x0+i) + site/4 + 0.5)*half_cell;
                        double const y = -0.64 + (2*(y0+j) + (site/2)%2 + 0.5)*half_cell;
                        double const z = -0.8 + (2*(z0+k) + site%2 + 0.5)*half_cell;
                        if (record[0] == 0.) { continue; }
                        require(x*x+y*y<0.521894377364455*0.521894377364455,"particle outside cylinder");
                        for (int pair = 0; pair < 4; ++pair) {
                            for (int sign : {1, -1}) {
                                data[0][p] = x;
                                data[1][p] = y;
                                data[2][p] = z;
                                for (int d = 0; d < 3; ++d) {
                                    data[3+d][p] = sign*record[1+3*pair+d];
                                }
                                attributes[0][p++] = record[0];
                            }
                        }
                    }
                }
            }
        }
        require(p <= count && p>0 && stream.peek() == std::char_traits<char>::eof(), "wrong block size");
        // Each rank supplies distinct particles. WarpX redistributes by physical position.
        pc.AddNParticles(0, p, data[0], data[1], data[2], data[3], data[4], data[5],
                         1, attributes, 0, {}, 1);
    }

    inline void initialize (ablastr::fields::MultiFabRegister& fields, MultiParticleContainer& species,
                            amrex::Geometry const& geometry, int finest)
    {
        auto const* directory = std::getenv("LOW_E_FRC_INIT");
        require(directory && *directory, "LOW_E_FRC_INIT must point to the initial data");
        std::string const root(directory);
        require(finest == 0 && amrex::ParallelDescriptor::NProcs() == 8, "requires one level, eight ranks");
        int n = 0;
        std::ifstream ready(root + "/ready.txt");
        require(bool(ready >> n) && n == 128, "missing or invalid ready.txt");
        for (int d = 0; d < 3; ++d) {
            require(geometry.Domain().smallEnd(d) == 0 && geometry.Domain().length(d) == (d==2?160:128) &&
                    geometry.isPeriodic(d) && geometry.ProbLo(d) == -(d==2?0.80:0.64) && geometry.ProbHi(d) == (d==2?0.80:0.64),
                    "PEC14 geometry mismatch");
        }
        auto& pc = species.GetParticleContainerFromName("proton");
        require(pc.TotalNumberOfParticles() == 0, "proton container already populated");
        int const block = amrex::ParallelDescriptor::MyProc();
        std::string const name = root + "/block_" + std::to_string(block/4)
                              + std::to_string((block/2)%2) + std::to_string(block%2) + ".bin";
        std::ifstream stream(name, std::ios::binary | std::ios::ate);
        long const expected = 113L*(n/2)*(n/2)*80*sizeof(double);
        require(stream && stream.tellg() == std::streampos(expected), "missing or incomplete " + name);
        stream.seekg(0);
        load_fields(stream, fields, n, block);
        load_protons(stream, pc, n, block);
        auto const total = pc.TotalNumberOfParticles();
        long want=0; require(bool(ready >> want) && total == want, "global particle count mismatch");
        amrex::Print() << "PEC14 initialized: cells=" << n << " particles=" << total << "\n";
    }
}

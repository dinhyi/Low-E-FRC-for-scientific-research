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
        if (!condition) { amrex::Abort("Low-E FRC (PEC7): " + message); }
    }

    inline void load_fields (std::ifstream& stream, ablastr::fields::MultiFabRegister& fields,
                             std::array<int,3> const& n, int const block)
    {
        using ablastr::fields::Direction;
        using warpx::fields::FieldType;
        std::array<int,3> const s = {n[0]/2, n[1]/2, n[2]/2};
        long const volume = long(s[0])*s[1]*s[2];
        std::vector<double> all(8L * 9L * volume);
        double* local = all.data() + long(block) * 9L * volume;
        require(bool(stream.read(reinterpret_cast<char*>(local), 9L * volume * sizeof(double))),
                "incomplete field section");
        require(std::all_of(local, local + 9L*volume, [](double v){return std::isfinite(v);}),
                "non-finite field");
        int const count_int = static_cast<int>(9L * volume);
        require(long(count_int) == 9L * volume, "field message overflow");
        int const result = MPI_Allgather(MPI_IN_PLACE, 0, MPI_DOUBLE, all.data(), count_int,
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
                for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
                    for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                        for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                            int const x = (i % n[0] + n[0]) % n[0];
                            int const y = (j % n[1] + n[1]) % n[1];
                            int const z = (k % n[2] + n[2]) % n[2];
                            int const owner = 4*(x/s[0]) + 2*(y/s[1]) + z/s[2];
                            long const cell = (long(x%s[0])*s[1] + y%s[1])*s[2] + z%s[2];
                            host[idx++] = all[(9L*owner + c)*volume + cell];
                        }
                    }
                }
                amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.data(), host.data()+host.size(),
                                 fab.dataPtr(0));
            }
        }
    }

    inline void load_protons (std::ifstream& stream, WarpXParticleContainer& pc,
                              std::array<int,3> const& n, double const dx,
                              double const rw, int const block)
    {
        using Reals = amrex::Vector<amrex::ParticleReal>;
        std::array<int,3> const s = {n[0]/2, n[1]/2, n[2]/2};
        long const count = 64L*s[0]*s[1]*s[2];
        std::array<Reals,6> data;
        for (auto& component : data) { component.resize(count); }
        amrex::Vector<Reals> attributes(1);
        attributes[0].resize(count);
        double const half_cell = 0.5*dx;
        double const lo_x = -0.5*n[0]*dx;
        double const lo_y = -0.5*n[1]*dx;
        double const lo_z = -0.5*n[2]*dx;
        double const r2_lim = (rw + 1.e-12)*(rw + 1.e-12);
        int const x0 = s[0]*(block/4), y0 = s[1]*((block/2)%2), z0 = s[2]*(block%2);
        std::vector<double> plane(long(s[1])*s[2]*8L*13L);
        long p = 0;
        for (int i = 0; i < s[0]; ++i) {
            require(bool(stream.read(reinterpret_cast<char*>(plane.data()), plane.size()*sizeof(double))),
                    "incomplete particle plane");
            require(std::all_of(plane.begin(), plane.end(), [](double v){return std::isfinite(v);}),
                    "non-finite particle record");
            auto const* record = plane.data();
            for (int j = 0; j < s[1]; ++j) {
                for (int k = 0; k < s[2]; ++k) {
                    for (int site = 0; site < 8; ++site, record += 13) {
                        require(record[0] >= 0., "weight must be non-negative");
                        double const x = lo_x + (2*(x0+i) + site/4 + 0.5)*half_cell;
                        double const y = lo_y + (2*(y0+j) + (site/2)%2 + 0.5)*half_cell;
                        double const z = lo_z + (2*(z0+k) + site%2 + 0.5)*half_cell;
                        if (record[0] == 0.) { continue; }
                        require(x*x + y*y < r2_lim, "particle outside cylinder");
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
        require(p <= count && p > 0 && stream.peek() == std::char_traits<char>::eof(), "wrong block size");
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
        std::array<int,3> n = {0, 0, 0};
        double dx = 0., rw = 0.;
        long want = 0;
        std::ifstream ready(root + "/ready.txt");
        require(bool(ready >> n[0] >> n[1] >> n[2] >> dx >> rw >> want), "missing or invalid ready.txt");
        require(dx > 0. && rw > 0. && want > 0, "invalid metadata in ready.txt");
        for (int d = 0; d < 3; ++d) {
            require(n[d] >= 16 && n[d] % 2 == 0, "grid dimensions must be even >= 16");
            double const half_len = 0.5*n[d]*dx;
            require(geometry.Domain().smallEnd(d) == 0 && geometry.Domain().length(d) == n[d] &&
                    geometry.isPeriodic(d) &&
                    std::abs(geometry.ProbLo(d) + half_len) < 1.e-12 &&
                    std::abs(geometry.ProbHi(d) - half_len) < 1.e-12,
                    "PEC7 geometry mismatch");
        }
        auto& pc = species.GetParticleContainerFromName("proton");
        require(pc.TotalNumberOfParticles() == 0, "proton container already populated");
        int const block = amrex::ParallelDescriptor::MyProc();
        std::string const name = root + "/block_" + std::to_string(block/4)
                              + std::to_string((block/2)%2) + std::to_string(block%2) + ".bin";
        std::ifstream stream(name, std::ios::binary | std::ios::ate);
        long const expected = 113L*long(n[0]/2)*long(n[1]/2)*long(n[2]/2)*sizeof(double);
        require(stream && stream.tellg() == std::streampos(expected), "missing or incomplete " + name);
        stream.seekg(0);
        load_fields(stream, fields, n, block);
        load_protons(stream, pc, n, dx, rw, block);
        auto const total = pc.TotalNumberOfParticles();
        require(total == want, "global particle count mismatch");
        amrex::Print() << "PEC7 initialized: cells=" << n[0] << "x" << n[1] << "x" << n[2]
                       << " rw=" << rw << " particles=" << total << "\n";
    }
}

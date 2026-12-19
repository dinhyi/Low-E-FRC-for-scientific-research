#pragma once
#include <fstream>
#include <vector>
#include <string>
#include <AMReX_Gpu.H>
#include "Fields.H"
// Save native lower staggered samples and the real EB flags on each local patch.
template<class Fields, class Flags>
static void pec_snapshot(Fields& fields, Flags& eb, Flags& bb, int step) {
    using ablastr::fields::Direction;
    using warpx::fields::FieldType;
    auto* bx=fields.get(FieldType::Bfield_fp,Direction{0},0);
    for (amrex::MFIter it(*bx,false); it.isValid(); ++it) {
        auto cell=amrex::enclosedCells(it.validbox());
        auto lo=cell.smallEnd();
        std::ofstream stream("native_"+std::to_string(step)+"_"+std::to_string(it.index())+".bin",std::ios::binary);
        int dim[]={lo[0],lo[1],lo[2],cell.length(0),cell.length(1),cell.length(2)};
        stream.write(reinterpret_cast<char*>(dim),sizeof(dim));
        auto save=[&](auto& fab) {
            using T=std::remove_pointer_t<decltype(fab.dataPtr(0))>;
            std::vector<T> host(fab.box().numPts());
            amrex::Gpu::copy(amrex::Gpu::deviceToHost,fab.dataPtr(0),fab.dataPtr(0)+host.size(),host.data());
            auto b=fab.box();
            for(int k=lo[2];k<=cell.bigEnd(2);++k)
                for(int j=lo[1];j<=cell.bigEnd(1);++j){
                    auto offset=(lo[0]-b.smallEnd(0))+b.length(0)*((j-b.smallEnd(1))+b.length(1)*(k-b.smallEnd(2)));
                    stream.write(reinterpret_cast<char*>(host.data()+offset),sizeof(T)*dim[3]);
                }
        };
        for(int c=0;c<6;++c) save((*fields.get(c<3?FieldType::Bfield_fp:FieldType::Efield_fp,Direction{c%3},0))[it]);
        for(int c=0;c<6;++c) save((*(c<3?bb:eb)[0][c%3])[it]);
        if(step>0) save((*fields.get(FieldType::rho_fp,0))[it]);
        if(!stream) amrex::Abort("PEC snapshot failed");
    }
}

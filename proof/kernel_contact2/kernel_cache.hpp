#pragma once
#include <array>
#include <memory>
namespace tzcache {
inline tagmesh::Grid copy(const double *params,int grid,int angles) {
    struct Entry {
        std::array<double,10> p{};
        int grid=0,angles=0;
        std::unique_ptr<tagmesh::Grid> original;
    };
    thread_local Entry last;
    if(!last.original || grid!=last.grid || angles!=last.angles ||
       std::memcmp(params,last.p.data(),sizeof(double)*10)!=0) {
        auto fresh=std::make_unique<tagmesh::Grid>(params,grid,angles);
        last.original=std::move(fresh);
        std::copy_n(params,10,last.p.begin());
        last.grid=grid;last.angles=angles;
    }
    return *last.original;
}
}

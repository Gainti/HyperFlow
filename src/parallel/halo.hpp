#pragma once
#include "io/hdf5.hpp"
#include <filesystem>
#ifdef DISTRIBUTED
#include <mpi.h>
#endif

namespace hyperflow {
#ifdef DISTRIBUTED
struct Halo {
  int rank, size;
  vector<int> neighbors;
  vector<MPI_Request> req;
  enum class Direction { Both, Gradients, Fluxes };
  vector<vector<int>> links, left, right;
  vector<vector<double>> tx, rx;
  Halo(int &argc, char **&argv) {
    int level;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &level);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    links.resize(size);
    left.resize(size);
    right.resize(size);
    tx.resize(size);
    rx.resize(size);
    filesystem::current_path("rank" + to_string(rank));
  }
  ~Halo() {
    if (uncaught_exceptions())
      MPI_Abort(MPI_COMM_WORLD, 2);
    MPI_Finalize();
  }
  void setup(H5File &h, const Mat &faces, int owned) {
    Mat peers = readData(h, "peers", 1);
    check(peers.rows() == faces.rows(), "MPI face count");
    for (int k = 0; k < peers.rows(); k++) {
      if (peers(k) < 0) continue;
      int p = int(peers(k));
      check(p < size && p != rank && faces(k, 1) >= 0 &&
            (faces(k, 0) < owned) != (faces(k, 1) < owned), "invalid MPI peer");
      links.at(p).push_back(k);
      (faces(k, 0) < owned ? left : right)[p].push_back(k);
    }
    for (int p = 0; p < size; p++)
      if (!links[p].empty()) neighbors.push_back(p);
    req.reserve(2 * neighbors.size());
  }
  // Both ranks need neighbor states for reconstruction. Only the owner
  // of face.i evaluates the numerical flux and needs face.j's gradients.
  template <class Pack, class Unpack>
  void exchange(int width, Pack pack, Unpack unpack, Direction direction = Direction::Both) {
    const auto &send = direction == Direction::Both ? links :
                       direction == Direction::Fluxes ? left : right;
    const auto &recv = direction == Direction::Both ? links :
                       direction == Direction::Fluxes ? right : left;
    req.clear();
    for (int p : neighbors) {
      if (recv[p].empty()) continue;
      rx[p].resize(width * recv[p].size());
      MPI_Irecv(rx[p].data(), rx[p].size(), MPI_DOUBLE, p, 0, MPI_COMM_WORLD,
                &req.emplace_back());
    }
    for (int p : neighbors) {
      if (send[p].empty()) continue;
      tx[p].resize(width * send[p].size());
      for (size_t t = 0; t < send[p].size(); t++)
        pack(send[p][t], tx[p].data() + t * width);
      MPI_Isend(tx[p].data(), tx[p].size(), MPI_DOUBLE, p, 0, MPI_COMM_WORLD,
                &req.emplace_back());
    }
    MPI_Waitall(req.size(), req.data(), MPI_STATUSES_IGNORE);
    for (int p : neighbors)
      for (size_t t = 0; t < recv[p].size(); t++)
        unpack(recv[p][t], rx[p].data() + t * width);
  }
};
inline double minimum(double a) {
  double b;
  MPI_Allreduce(&a, &b, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  return b;
}
#else
inline double minimum(double a) { return a; }
#endif
} // namespace hyperflow

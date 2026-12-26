#ifdef DISTRIBUTED
#include <mpi.h>
struct Halo {
  int rank, size;
  vector<vector<int>> links;
  vector<vector<double>> tx, rx;
  Halo(int &argc, char **&argv) {
    int level;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &level);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    links.resize(size);
    tx.resize(size);
    rx.resize(size);
    filesystem::current_path("rank" + to_string(rank));
  }
  ~Halo() {
    if (uncaught_exceptions())
      MPI_Abort(MPI_COMM_WORLD, 2);
    MPI_Finalize();
  }
  void setup(H5File &h) {
    Mat peers = readData(h, "peers", 1);
    for (int k = 0; k < peers.rows(); k++)
      if (peers(k) >= 0)
        links.at(int(peers(k))).push_back(k);
  }
  template <class Pack, class Unpack>
  void exchange(int width, Pack pack, Unpack unpack) {
    vector<MPI_Request> req;
    req.reserve(2 * size);
    for (int p = 0; p < size; p++)
      if (!links[p].empty()) {
        int n = width * links[p].size();
        tx[p].resize(n);
        rx[p].resize(n);
        for (size_t t = 0; t < links[p].size(); t++)
          pack(links[p][t], tx[p].data() + t * width);
        MPI_Irecv(rx[p].data(), n, MPI_DOUBLE, p, 0, MPI_COMM_WORLD,
                  &req.emplace_back());
        MPI_Isend(tx[p].data(), n, MPI_DOUBLE, p, 0, MPI_COMM_WORLD,
                  &req.emplace_back());
      }
    MPI_Waitall(req.size(), req.data(), MPI_STATUSES_IGNORE);
    for (int p = 0; p < size; p++)
      for (size_t t = 0; t < links[p].size(); t++)
        unpack(links[p][t], rx[p].data() + t * width);
  }
};
double minimum(double a) {
  double b;
  MPI_Allreduce(&a, &b, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  return b;
}
#else
double minimum(double a) { return a; }
#endif

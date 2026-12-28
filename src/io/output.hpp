#pragma once
#include "io/hdf5.hpp"
#include "mesh/face.hpp"
#include <filesystem>
#include <fstream>

namespace hyperflow {
inline void writeWall(const vector<Face> &faces, const Mat &W, const string &path = "wall.csv") {
  ofstream wall(path);
  wall.exceptions(ios::failbit | ios::badbit);
  wall.precision(17);
  wall << "face,area,q_total_W_m2,normal_momentum_Pa,q_tr,q_v,q_diff,p_cell_Pa,"
          "x,y,z,traction_x_Pa,traction_y_Pa,traction_z_Pa\n";
  for (size_t k = 0; k < faces.size(); k++) {
    auto &f = faces[k];
    if (f.bc == 4 || f.bc == 5)
      wall << k << "," << f.a << "," << f.heat << ","
           << f.f.segment<3>(1).dot(f.n) << "," << f.qtr << "," << f.qv << ","
           << f.qdiff << "," << W(f.i, 4) << "," << f.x[0] << "," << f.x[1]
           << "," << f.x[2] << "," << f.f[1] << "," << f.f[2] << "," << f.f[3] << "\n";
  }
}

template<class WriteExtra>
void saveCheckpoint(const string &snapshot, const Mat &hash, const Mat &ids,
                    const Mat &U, int owned, int step, double time, bool backoff,
                    bool adaptive, double cflCap, double lastMassNorm, WriteExtra writeExtra) {
  Mat state(2, 1);
  state << step, time;
  {
    H5File out("new.h5", H5F_ACC_TRUNC);
    save(out, "digest", hash);
    save(out, "cell_id", ids.topRows(owned));
    save(out, "state", state);
    if (backoff) {
      Mat control(1+int(adaptive),1);
      control(0) = cflCap;
      if (adaptive) control(1) = lastMassNorm;
      save(out, "cfl_cap", control);
    }
    save(out, "U", U.topRows(owned));
    writeExtra(out);
  }
  {
    H5File test("new.h5", H5F_ACC_RDONLY);
    check(readData(test, "U", 5) == U.topRows(owned), "checkpoint");
  }
  // Visualization snapshots never rotate the two restart slots.
  if (!snapshot.empty()) {
    filesystem::rename("new.h5", snapshot);
    return;
  }
  if (filesystem::exists("latest.h5"))
    filesystem::rename("latest.h5", "previous.h5");
  filesystem::rename("new.h5", "latest.h5");
}
} // namespace hyperflow

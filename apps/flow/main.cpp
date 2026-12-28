#include "flow/driver/run.hpp"
#include <H5Cpp.h>
#include <iostream>

int main(int argc, char **argv) try {
  return hyperflow::run(argc, argv);
} catch (H5::Exception &e) {
  std::cerr << e.getDetailMsg() << std::endl;
  return 2;
} catch (std::exception &e) {
  std::cerr << e.what() << std::endl;
  return 1;
}

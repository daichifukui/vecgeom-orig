// Framework: uses geo on the host first (like G4VG), then loads the physics plugin
#include "api.h"
#include <cstdio>
#include <dlfcn.h>
int main(int, char **argv)
{
  *GeoHostInstance() = 42;
  void *h            = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
  if (!h) {
    printf("dlopen: %s\n", dlerror());
    return 10;
  }
  auto check = reinterpret_cast<int (*)(const char *)>(dlsym(h, "PluginCheck"));
  if (!check) {
    printf("dlsym failed\n");
    return 11;
  }
  int rc = check("plugin");
  if (*GeoHostInstance() != 42) {
    printf("plugin: host instance not shared -> FAIL\n");
    return 12;
  }
  return rc;
}

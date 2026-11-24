// Experiment code without device code (Gaussino physics factory, Athena physics list)
#include "api.h"
#include <cstdio>
int PhysCheck(const char *who)
{
  const int n   = 1000;
  double sum    = 0;
  int calls     = 0;
  int rc        = RunTransport(n, &sum, &calls);
  double expect = 3. * n * (n - 1) / 2. + 0.5 * n;
  bool single   = GeoHostInstance() == TransportSeesGeoInstance();
  bool ok       = rc == 0 && sum == expect && calls == n && single;
  printf("%-12s rc=%d checksum=%.1f geoCalls=%d singleHostInstance=%d -> %s\n", who, rc, sum, calls, single,
         ok ? "PASS" : "FAIL");
  return ok ? 0 : 1;
}

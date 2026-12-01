#pragma once
// Host API, no HIP headers: what host-only consumers see
int *GeoHostInstance();
extern "C" int RunTransport(int n, double *checksum, int *geoCalls);
extern "C" int *TransportSeesGeoInstance();
int PhysCheck(const char *who);

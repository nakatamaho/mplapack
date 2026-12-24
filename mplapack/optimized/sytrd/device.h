#pragma once
namespace dd_trd {
struct device;
struct times {
    double upload=0, download=0, exchange=0, symv=0, syr2k=0;
};
bool fits(int n);
device *create(int n, bool upper, bool verbose, const void *matrix, times &t);
void destroy(device *);
void download(device *, int column, int count, void *panel);
void multiply(device *, int size, const void *v, void *w);
void update(device *, int size, const void *panel, const void *work);
}

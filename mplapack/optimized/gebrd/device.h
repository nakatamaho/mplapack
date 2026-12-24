#pragma once
namespace dd_brd {
struct device;
struct times {
    double gemv[2]{}, terms[2]{}, transfers=0, updates=0;
};
device *create(int m,int n,bool profile,times &t);
void upload(device *,const void *a);
void destroy(device *);
void download(device *,int offset,bool tail,void *a);
void multiply(device *,bool trans,int rows,int cols,const void *x,int inc,void *y);
void update(device *,int offset,const void *a,const void *xy);
}

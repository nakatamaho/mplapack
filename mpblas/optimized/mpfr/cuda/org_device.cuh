// Included inside mpfr_trd. Right TRMM into a separate W buffer: emulate
// the reference scatter for one destination, including its traversal order.
DEV bool unity(const F &a, const F &one) {
    if (a.is_zero() || a.sign != one.sign || a.exp != one.exp) return false;
    for (int i = 0; i < int(sizeof(a.m) / sizeof(a.m[0])); ++i)
        if (a.m[i] != one.m[i]) return false;
    return true;
}
DEV bool unity(const Z &a, const Z &one) { return unity(a.re, one.re) && empty1(a.im); }
DEV void subtract(E &e, F &a, const F &b) { e.sub(a, a, b); }
DEV void subtract(E &e, Z &a, const Z &b) {
    subtract(e, a.re, b.re);
    subtract(e, a.im, b.im);
}

template<class T> __global__ void right_tri(int n, int k, T *a, int ld, bool upper, bool trans, bool unit,
                                           T *x, T *y, T one, Status status) {
    int h = blockIdx.x * 64 + threadIdx.x, i = h % n, j = h / n;
    if (j >= k) return;
    E e{status.range};
    T d = one, z = x[h];
    if (!unit) {
        T v = a[j + j * ld];
        if (trans) adj(v);
        mul(e, d, one, v);
    }
    if (!trans || !unity(d, one)) mul(e, z, d, x[h]);
    // N: both triangles accumulate ascending. C: upper scatters
    // ascending and lower descending, after destination scaling.
    int first = upper ? (trans ? j + 1 : 0) : (trans ? j - 1 : j + 1);
    int end = upper && !trans ? j : (!upper && trans ? -1 : k);
    for (int l = first; l != end; l += trans && !upper ? -1 : 1) {
        T v = trans ? a[j + l * ld] : a[l + j * ld], b, p;
        if (empty1(v)) continue;
        if (trans) adj(v);
        mul(e, b, one, v);
        mul(e, p, b, x[i + l * n]);
        add(e, z, p);
    }
    y[h] = z;
    check(e, status);
}

template<class T> __global__ void strip(bool row, bool finish, int n, int k, T *c, int ld, T *w, Status status) {
    int h = blockIdx.x * 64 + threadIdx.x, i = h % n, j = h / n;
    if (j >= k) return;
    T &a = c[row ? i + ld * j : j + ld * i];
    T b = finish ? w[h] : a;
    if (!row) adj(b);
    if (finish) {
        E e{status.range};
        subtract(e, a, b);
        check(e, status);
    } else w[h] = b;
}

// CN is a dot product, unlike NC/NN (the existing update kernel).
template<class T> __global__ void projection(int n, int k, int m, T *c, int ld, T *v, int lv, T *w, T one, Status status) {
    int h = blockIdx.x * 64 + threadIdx.x, i = h % n, j = h / n;
    if (j >= k) return;
    E e{status.range};
    T dot, a, b;
    zero(dot);
    for (int l = 0; l < m; ++l) {
        a = c[l + i * ld];
        adj(a);
        mul(e, b, a, v[l + j * lv]);
        add(e, dot, b);
    }
    mul(e, a, one, dot);
    mul(e, b, one, w[h]);
    add(e, a, b);
    w[h] = a;
    check(e, status);
}

// m = reflector length, n = number of vectors. V and T packed;
// W and Y ping-pong. Only the three LARFB cases needed for Q formation.
template<class T> void reflect(bool row, bool back, int m, int n, int k, T *v, T *t, T *c, int ld,
                              T *w, T *y, T one, T minus, Status s) {
    int blocks = (n * k + 63) / 64, lv = row ? k : m, r = m - k;
    T *strip_c = c + (back ? r : 0), *tri = v + (back ? r : 0);
    T *body = c + (back ? 0 : row ? ld * k : k), *tail = v + (back ? 0 : row ? lv * k : k);
    strip<<<blocks,64>>>(row, false, n, k, strip_c, ld, w, s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    right_tri<<<blocks,64>>>(n,k,tri,lv,row || back,row,true,w,y,one,s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    if (row)
        update<false,true><<<blocks,64>>>(false,n,k,r,body,ld,tail,lv,y,n,one,s);
    else
        projection<<<blocks,64>>>(n,k,r,body,ld,tail,lv,y,one,s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    right_tri<<<blocks,64>>>(n,k,t,k,!back,true,false,y,w,one,s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    if (row)
        update<false,false><<<(n*r+63)/64,64>>>(false,n,r,k,w,n,tail,lv,body,ld,minus,s);
    else
        update<false,true><<<(n*r+63)/64,64>>>(false,r,n,k,tail,lv,w,n,body,ld,minus,s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    right_tri<<<blocks,64>>>(n,k,tri,lv,row || back,!row,true,w,y,one,s);
    if (cudaPeekAtLastError() != cudaSuccess) return;
    strip<<<blocks,64>>>(row,true,n,k,strip_c,ld,y,s);
}
template void reflect(bool,bool,int,int,int,F*,F*,F*,int,F*,F*,F,F,Status);
template void reflect(bool,bool,int,int,int,Z*,Z*,Z*,int,Z*,Z*,Z,Z,Status);

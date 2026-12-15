// Prove diag(lambda) - [F(g_j-g_i)] is positive definite on the finite grid
// of *true* signed zero ordinates, given the rational brackets checked upstream.
// Build: g++ -O3 -std=c++17 schur.cpp -o schur
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

using I = std::int64_t;
using W = __int128_t;

constexpr int N = 22491;
constexpr int B = 192;
constexpr I S = 1'000'000'000'000LL;
constexpr I Q = 10'000'000'000LL;
constexpr I LIMIT = 1'000'000'000'000'000LL;

[[noreturn]] void fail(const char* what) {
    std::cerr << "FAIL: " << what << "\n";
    std::exit(2);
}
I checked(W value) {
    if (value < -W(LIMIT) || value > W(LIMIT)) fail("arithmetic guard");
    return static_cast<I>(value);
}
I read_number() {
    I value;
    if (!(std::cin >> value)) fail("short input");
    return checked(value);
}
struct C {
    I re = 0, im = 0;
};

int main() {
    I kk = read_number();
    if (kk < 1 || kk > 128) fail("degree");
    int K = static_cast<int>(kk);
    std::vector<C> y(K+2);
    for (int j = 0; j <= K; ++j) {
        y[j] = {read_number(), read_number()};
        if (std::abs(y[j].re)+std::abs(y[j].im) > S) fail("coefficient size");
    }
    if (y[0].im != 0) fail("non-real constant");
    for (int j = 0; j <= K; ++j) {
        if (std::abs(y[j+1].re-y[j].re)+std::abs(y[j+1].im-y[j].im) > S)
            fail("Lipschitz guard");
    }
    constexpr int n = 2*N;
    std::vector<I> g(n), lambda(n);
    for (int j = 0; j < N; ++j) {
        I pos = read_number(), lam = read_number();
        if (pos <= Q || pos >= 20000*Q || lam <= 0) fail("data range");
        g[N+j] = pos;
        g[N-1-j] = -pos;
        lambda[N+j] = lambda[N-1-j] = lam;
    }
    std::cin >> std::ws;
    if (!std::cin.eof()) fail("extra input");
    for (int i = 1; i < n; ++i)
        if (g[i] <= g[i-1]) fail("unsorted nodes");

    // row(i)[k] is entry (i,i+k), scaled by S. The actual initial row
    // error has l1 norm at most E/S, including interpolation rounding.
    constexpr I E = 2*B*(4*(S/Q)+2);
    std::vector<C> table(n*(B+1));
    auto row = [&](int i) { return table.data()+i*(B+1); };
    std::vector<int> width(n);
    int max_width = 0;
    for (int i = 0; i < n; ++i) {
        C* t = row(i);
        t[0] = {checked(W(lambda[i])-y[0].re-E), 0};
        for (int j = i+1; j < n; ++j) {
            I gap = g[j]-g[i];
            if (gap >= (K+1)*Q+4) break;
            if (j-i > B) fail("bandwidth");
            if (gap >= (K+1)*Q) continue;
            int m = int(gap/Q);
            I r = gap%Q;
            // The negative interpolant. Reversing all frequency arguments
            // merely conjugates the Hermitian form.
            t[j-i] = {
                checked(-(W(Q-r)*y[m].re+W(r)*y[m+1].re)/Q),
                checked(-(W(Q-r)*y[m].im+W(r)*y[m+1].im)/Q)
            };
            width[i] = j-i;
        }
        max_width = std::max(max_width,width[i]);
        if (i > 0 && width[i]+1 < width[i-1]) fail("non-nested fronts");
    }
    I min_pivot = LIMIT;
    for (int i = 0; i < n; ++i) {
        const C* f = row(i);
        I p = f[0].re;
        if (p <= 0 || f[0].im != 0) fail("nonpositive or non-real pivot");
        min_pivot = std::min(min_pivot,p);
        int m = width[i];
        for (int a = 1; a <= m; ++a) {
            C* t = row(i+a);
            if (m-a > width[i+a]) fail("fill outside front");
            W r = f[a].re, s = f[a].im;
            for (int b = a; b <= m; ++b) {
                W u = f[b].re, v = f[b].im;
                C& e = t[b-a];
                e.re = checked(W(e.re)-(r*u+s*v)/p);
                e.im = checked(W(e.im)-(r*v-s*u)/p);
            }
            // Each complex rounding error is < 2/S. A downward diagonal
            // shift of 2m/S covers the affected m by m Hermitian block.
            t[0].re = checked(W(t[0].re)-2*m);
        }
    }
    std::cout << n << ' ' << max_width << ' ' << min_pivot << '\n';
}

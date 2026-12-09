#include "poly.h"




// useful math
static inline int64_t modExp(int64_t x, int64_t expon, int64_t prime) {
    int64_t base = x % prime;
    if (base < 0) { base += prime; }
    int64_t ret = 1;
    while (expon > 0) {
        if (expon & 1) { ret = (ret * base) % prime; }
        base = (base * base) % prime;
        expon >>= 1;
    }
    return ret;    
}


static inline int64_t modInverse(int64_t x, int64_t prime) {
    return modExp(x, prime-2, prime);
}

// Assume that the range is given in [0, p)
static inline std::vector<int64_t> pointMulVec(
    const std::vector<int64_t> &a,
    const std::vector<int64_t> &b,
    int64_t prime
) {
    uint32_t n = a.size();
    std::vector<int64_t> ret(n);
    for (uint32_t i = 0; i < n; i++) {
        ret[i] = (a[i] * b[i]) % prime;
    }
    return ret;
}

// it returns x^e
std::vector<int64_t> modExpVec(
    const std::vector<int64_t> &base,
    uint32_t expon,
    int64_t prime
) {
    uint32_t n = base.size();
    std::vector<int64_t> ret(n);
    for (uint32_t i = 0; i < n; i++) {
        uint64_t _tmp = liftToUint(base[i], prime);
        ret[i] = downToSint(modExp(_tmp, expon, prime), prime);
    }
    return ret;
}

// it returns x^1, x^2, ..., x^d
std::vector<std::vector<int64_t>> modSeqExpVec(
    const std::vector<int64_t> &base,
    uint32_t expon,
    int64_t prime
) {
    uint32_t n = base.size();
    std::vector<std::vector<int64_t>> ret(expon);
    ret[0] = base;
    for (uint32_t i = 0; i < n; i++) {
        ret[0][i] = liftToUint(ret[0][i], prime);
    }

    for (uint32_t i = 2; i <= expon; i++) {
        ret[i-1] = pointMulVec(ret[i/2-1], ret[i/2 - 1 + (i&1)], prime);
    }

    // Normalize 
    for (uint32_t i = 0; i < expon; i++) {
        for (uint32_t j = 0; j < n; j++) {
            ret[i][j] = downToSint(ret[i][j], prime);
        }
    }
    return ret;
}

// Montgomery Trick; batch inversion
void modInverseBatch(
    const std::vector<int64_t> &in,
    std::vector<int64_t> &out,
    int64_t prime
) {
    uint32_t n = in.size();
    out.resize(n);
    std::vector<int64_t> pre(n + 1);
    pre[0] = 1;
    for (uint32_t i = 0; i < n; i++) {
        pre[i + 1] = (pre[i] * in[i]) % prime;
    }
    int64_t inv = modInverse(pre[n], prime);
    for (uint32_t i = n; i-- > 0; ) {
        out[i] = (pre[i] * inv) % prime;
        inv = (inv * in[i]) % prime;
    }
}



static void polyTrim(std::vector<int64_t> &a) {
    while (a.size() > 1 && a.back() == 0) {a.pop_back(); }
}

// Scoolbook Mult
std::vector<int64_t> polyMulSchoolbook(
    const std::vector<int64_t>& a,
    const std::vector<int64_t>& b,
    int64_t prime
) {
    if (a.empty() || b.empty()) {
        return std::vector<int64_t>();
    }
    std::vector<int64_t> ret(a.size() + b.size() - 1, 0);
    for (uint32_t i = 0; i < a.size(); i++) {
        int64_t ai = a[i] % prime;
        if (ai < 0) {
            ai += prime;
        }
        if (ai == 0) {
            continue;
        }
        for (uint32_t j = 0; j < b.size(); j++) {
            int64_t bj = b[j] % prime;
            if (bj < 0) {
                bj += prime;
            }
            ret[i + j] = (ret[i + j] + ai * bj) % prime;
        }
    }
    return ret;
}


// Inner Loop
// Assume already a, b are already padded well & a power of two degree; 
AlignedVector64<uint64_t> polyMulNTTAligned(
    NTTCTX &ctx,
    const AlignedVector64<uint64_t> &a,
    const AlignedVector64<uint64_t> &b    
) {
    
    uint64_t len = a.size();
    NTT& ntt = ctx.Get(len);
    AlignedVector64<uint64_t> fa(len), fb(len), fc(len);
    ntt.ComputeForward(fa.data(), a.data(), 1, 1);
    ntt.ComputeForward(fb.data(), b.data(), 1, 1);
    EltwiseMultMod(fc.data(), fa.data(), fb.data(), len, ctx.prime, 1);
    ntt.ComputeInverse(fc.data(), fc.data(), 1, 1);    
    return fc;
}

std::vector<int64_t> polyMulNTT(
    NTTCTX &ctx,
    const std::vector<int64_t> &a,
    const std::vector<int64_t> &b
) {
    uint64_t need = a.size() + b.size() - 1;
    uint64_t len = 2;
    while (len < need) {len <<= 1; }

    AlignedVector64<uint64_t> fa(len, 0), fb(len, 0);
    for (uint32_t i = 0; i < a.size(); i++) {
        fa[i] = liftToUint(a[i], ctx.prime);
    }
    for (uint32_t i = 0; i < b.size(); i++) {
        fb[i] = liftToUint(b[i], ctx.prime);
    }    
    AlignedVector64<uint64_t> fc = polyMulNTTAligned(ctx, fa, fb);

    std::vector<int64_t> ret(need);
    for (uint32_t i = 0; i < need; i++) {
        ret[i] = (int64_t)fc[i];
    }
    return ret;
}


// Unified Interface
std::vector<int64_t> polyMul(
    NTTCTX &ctx,
    const std::vector<int64_t> &a,
    const std::vector<int64_t> &b
) {
    if (a.size() <= SCHOOLBOOK_MAX || b.size() <= SCHOOLBOOK_MAX) {
        return polyMulSchoolbook(a, b, (int64_t)ctx.prime);
    }
    else {
        return polyMulNTT(ctx, a, b);
    }
}



// Subproduct Tree for computing (x-a1)(x-a2)...(x-an)
// It stores all intermediate representations
SubProductTree buildSubProductTree(
    NTTCTX &ctx,
    const std::vector<int64_t> &xs
) {
    SubProductTree tree;
    tree.n = xs.size();

    std::vector <AlignedVector64<uint64_t>> leaves(tree.n);
    std::vector<uint32_t> degs(tree.n, 1);
    // Leaf nodes 
    for (uint32_t i = 0; i < tree.n; i++) {
        leaves[i] = AlignedVector64<uint64_t>(2, 0);
        leaves[i][0] = liftToUint(-xs[i], ctx.prime);
        leaves[i][1] = 1;
    }
    tree.levels.push_back(std::move(leaves));

    // Build paraent nodes
    while (tree.levels.back().size() > 1) {
        std::vector<AlignedVector64<uint64_t>> &prev = tree.levels.back();
        std::vector<AlignedVector64<uint64_t>> next;
        std::vector<uint32_t> nextDegs;

        uint32_t i = 0;
        for (; i + 1 < prev.size(); i+= 2) {
            // Here, we use degrees as an internal representation
            uint64_t need = degs[i] + degs[i+1] + 1;
            uint64_t len = 2;
            while (len < need) {len <<= 1;}
            prev[i].resize(len, 0);
            prev[i+1].resize(len, 0);
            next.push_back(polyMulNTTAligned(ctx, prev[i], prev[i+1]));
            nextDegs.push_back(degs[i] + degs[i+1]);
        }
        // Handle odd degree
        if (i < prev.size()) {
            next.push_back(prev[i]);
            nextDegs.push_back(degs[i]);
        }
        degs = std::move(nextDegs);
        tree.levels.push_back(std::move(next));
    }
    return tree;
}

// high-level API for (x-a1)(x-a2)...(x-an)
std::vector<int64_t> constructZeroPoly(
    NTTCTX &ctx, 
    const std::vector<int64_t> &xs
) {
    SubProductTree tree = buildSubProductTree(ctx, xs);
    const AlignedVector64<uint64_t> &root = tree.levels.back()[0];
    std::vector<int64_t> ret(xs.size() + 1);
    for (uint32_t i = 0; i <=xs.size(); i++) {
        ret[i] = downToSint(root[i], ctx.prime);
    }
    return ret;
}

// Fast path for small degree
// Assume that xs's are already lifted to [0, prime)
std::vector<int64_t> constructZeroPolySmall(
    NTTCTX &ctx, 
    const std::vector<int64_t> &xs
) {
    uint64_t prime = ctx.prime;
    uint32_t n = xs.size();
    std::vector<int64_t> ret(n+1, 0);
    ret[0] = 1;

    // Multiply (x-xs[i]) on ret
    // f(x)(x-a) = xf(x) - af(x)
    for (uint32_t i = 0; i < n; i++) {
        uint64_t a = modNeg(xs[i], prime);

        // ret has degree i here; j = i + 1 sets the new leading coefficient (ret[i + 1] = ret[i])
        for (uint32_t j = i + 1; j > 0; j--) {
            ret[j] = (ret[j-1] + a * ret[j]) % prime;
        }
        ret[0] = (a * ret[0]) % prime;
    }

    // Finalize
    for (uint32_t i = 0; i < n+1; i++) {
        ret[i] = downToSint(ret[i], prime);
    }
    return ret;
}



LagBasis makeLagBasis (
    NTTCTX &ctx,
    const std::vector<int64_t> &xs
) {
    int64_t prime = (int64_t) ctx.prime;
    uint32_t n = xs.size();

    LagBasis basis;
    basis.Z = constructZeroPoly(ctx, xs);
    basis.L.resize(n);
    std::vector<int64_t> den(n);
    std::vector<std::vector<int64_t>>quo(n);

    for (uint32_t i = 0; i < n; i++) {
        int64_t xi = (int64_t)liftToUint(xs[i], ctx.prime);

        // long division Z / (x - xi)
        std::vector<int64_t> q(n);
        int64_t carry = 0;
        for (uint32_t k = n; k-- > 0; ) {
            carry = (basis.Z[k+1] + carry * xi) % prime;
            q[k] = carry;
        }
        // q(xi) = prod_{j \neq i} (xi - xj)
        int64_t d = 0;
        for (uint32_t k = n; k-- > 0; ) {
            d = (d * xi + q[k]) % prime;
        }
        den[i] = d;
        quo[i] = std::move(q);
    }
    std::vector<int64_t> dinv;
    modInverseBatch(den, dinv, prime);

    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t k = 0; k < n; k++) {
            quo[i][k] = (quo[i][k] * dinv[i]) % prime;
        }
        basis.L[i] = std::move(quo[i]);
    }
    return basis;
}


std::vector<int64_t> lagrangeInterp(
    NTTCTX &ctx,
    const LagBasis &basis,
    const std::vector<int64_t> &ys
) {
    int64_t prime = (int64_t)ctx.prime;
    uint32_t n = basis.L.size();
    std::vector<int64_t> ret(n, 0);
    for (uint32_t i  = 0; i < n; i++) {
        int64_t y = (int64_t)liftToUint(ys[i], ctx.prime);
        if (y==0) {continue;}
        const std::vector<int64_t> &Li = basis.L[i];
        for (uint32_t k = 0; k < n; k++) {
            ret[k] = (ret[k] + Li[k] * y) % prime;
        }
    }
    return ret;
}



// The following codes are no longer used in our parameter settings
// Lagrange Interpolation
// Find h such that a(X) * h(X) = 1 mod x^k via Hensel Lifting
std::vector<int64_t> polyInverseSeries(
    NTTCTX &ctx,
    const std::vector<int64_t> &a,
    uint32_t k
) {
    int64_t prime = (int64_t)ctx.prime;
    // Initialize the base case
    std::vector<int64_t> h(1);
    h[0] = modInverse((int64_t)liftToUint(a[0], ctx.prime), prime);
    
    uint32_t l = 1;
    while (l < k) {
        uint32_t l2 = 2 * l;
        if (l2 > k) { l2 = k; }
        
        uint32_t na = a.size() < l2 ? a.size() : l2;
        std::vector<int64_t> at(a.begin(), a.begin() + na);

        // Need to compute h <- h * (2 - a * h)
        std::vector<int64_t> t = polyMul(ctx, at, h);
        if (t.size() > l2) { t.resize(l2); }
        
        // Compute 2 - a * h
        for (uint32_t i = 0; i < t.size(); i++) {
            int64_t v = (int64_t)liftToUint(t[i], ctx.prime);
            t[i] = v == 0 ? 0: prime - v;
        }
        t[0] = (t[0] + 2) % prime;

        // Finalize
        h = polyMul(ctx, h, t);
        if (h.size() > l2) {h.resize(l2); }
        l = l2;
    }
    h.resize(k, 0);
    return h;
}

// It computes (q,r) such that f = q * g + r
// Note that (rev(f) = rev(q) * rev(g) mod x^m (m = deg(q) + 1)
// We can compute rev(q) first and recover r from f - q*g
void polyDivMod(
    NTTCTX &ctx,
    const std::vector<int64_t> &f,
    const std::vector<int64_t> &g,
    std::vector<int64_t> &q,
    std::vector<int64_t> &r
) {
    int64_t prime = (int64_t)ctx.prime;
    std::vector<int64_t> ff(f.size()), gg(g.size());
    for (uint32_t i = 0; i < f.size(); i++) { 
        ff[i] = (int64_t)liftToUint(f[i], ctx.prime); 
    }
    for (uint32_t i = 0; i < g.size(); i++) { 
        gg[i] = (int64_t)liftToUint(g[i], ctx.prime); 
    }
    polyTrim(ff); polyTrim(gg);
    
    // We don't need to do something here!
    if (ff.size() < gg.size()) {
        q.assign(1, 0);
        r = ff;
        return;
    }

    // Comptue rev(g)^{-1} through Hensel lifting
    uint32_t m = ff.size() - gg.size() + 1;
    std::vector<int64_t> rf(ff.rbegin(), ff.rend());
    std::vector<int64_t> rg(gg.rbegin(), gg.rend());
    if (rf.size() > m) { rf.resize(m); }

    std::vector<int64_t> rgInv = polyInverseSeries(ctx, rg, m);
    std::vector<int64_t> rq = polyMul(ctx, rf, rgInv);
    if (rq.size() > m) { rq.resize(m); }
    rq.resize(m, 0);

    q.assign(rq.rbegin(), rq.rend());
    polyTrim(q);

    // Recover r from f - q * g 
    std::vector<int64_t> qg = polyMul(ctx, q, gg);
    r.assign(ff.size(), 0);
    for (uint32_t i = 0; i < ff.size(); i++) {
        int64_t v = i < qg.size() ? qg[i] : 0;
        int64_t d = ff[i] - v;
        r[i] = d < 0 ? d + prime : d;
    }
    r.resize(gg.size() > 1 ? gg.size() - 1 : 1);
    polyTrim(r);
}

// Utilities for SubPrudctTree
// Read the degree
static uint32_t nodeSpan(
    const SubProductTree &tree, uint32_t lev, uint32_t j
) {
    uint32_t lo = j, hi = j + 1;
    for (uint32_t k = lev; k > 0; k--) {
        lo = 2 * lo;
        hi = 2 * hi;
        if (hi > tree.levels[k-1].size()) { hi = tree.levels[k-1].size(); }
    }
    return hi - lo;
}

// Pick & fetch the node polynomial
static std::vector<int64_t> nodePoly(
    const SubProductTree &tree, uint32_t lev, uint32_t j
) {
    uint32_t deg = nodeSpan(tree, lev, j);
    const AlignedVector64<uint64_t> &src = tree.levels[lev][j];
    std::vector<int64_t> ret(deg + 1);
    for (uint32_t i = 0; i <= deg; i++) { ret[i] = (int64_t) src[i]; }
    return ret;
}

// Multipoint evaluation
std::vector<int64_t> polyMultipointEval(
    NTTCTX &ctx,
    const SubProductTree &tree,
    const std::vector<int64_t> &f
) {
    uint32_t top = tree.levels.size() - 1;

    std::vector<std::vector<int64_t>> cur(1);
    { 
        std::vector<int64_t> q;
        polyDivMod(ctx, f, nodePoly(tree, top, 0), q, cur[0]);
    }

    for (uint32_t lev = top; lev > 0; lev--) {
        const std::vector<AlignedVector64<uint64_t>> &below = tree.levels[lev - 1];
        std::vector<std::vector<int64_t>> next(below.size());
        for (uint32_t par = 0; par < cur.size(); par++) {
            for (uint32_t ch = 2 * par; ch <= 2 * par + 1 && ch < below.size(); ch++) {
                std::vector<int64_t> q;
                polyDivMod(ctx, cur[par], nodePoly(tree, lev - 1, ch), q, next[ch]);
            }
        }
        cur = std::move(next);
    }

    std::vector<int64_t> ret(tree.n);
    for (uint32_t i = 0; i < tree.n; i++) {
        ret[i] = cur[i].empty() ? 0 : (int64_t)liftToUint(cur[i][0], ctx.prime);
    }
    return ret;
}

// Lagrange Interpolation
std::vector<int64_t> polyDerivative(
    NTTCTX &ctx,
    const std::vector<int64_t> &f
) {
    int64_t prime = (int64_t)ctx.prime;
    if (f.size() <= 1) {
        return std::vector<int64_t>(1, 0);
    }
    std::vector<int64_t> ret(f.size() - 1);
    for (uint32_t i = 1; i < f.size(); i++) {
        int64_t c = (int64_t)liftToUint(f[i], ctx.prime);
        ret[i - 1] = (c * (int64_t)(i % (uint32_t)prime)) % prime;
    }
    return ret;
}

LagBasisLarge makeLagBasisLarge(
    NTTCTX &ctx,
    const std::vector<int64_t> &xs
) {
    LagBasisLarge basis;
    basis.tree = buildSubProductTree(ctx, xs);

    uint32_t n = xs.size();
    const AlignedVector64<uint64_t> &root = basis.tree.levels.back()[0];
    basis.Z.resize(n + 1);
    for (uint32_t i = 0; i <= n; i++) { basis.Z[i] = (int64_t)root[i]; }

    std::vector<int64_t> dZ = polyDerivative(ctx, basis.Z);
    std::vector<int64_t> d = polyMultipointEval(ctx, basis.tree, dZ);
    modInverseBatch(d, basis.dinv, (int64_t)ctx.prime);
    return basis;
}

std::vector<int64_t> polyCombineOnTree(
    NTTCTX &ctx,
    const SubProductTree &tree,
    const std::vector<int64_t> &c
) {
    int64_t prime = (int64_t)ctx.prime;
    std::vector<std::vector<int64_t>> cur(tree.n);
    for (uint32_t i = 0; i < tree.n; i++) {
        cur[i].assign(1, (int64_t)liftToUint(c[i], ctx.prime));
    }

    for (uint32_t lev = 0; lev + 1 < tree.levels.size(); lev++) {
        const std::vector<AlignedVector64<uint64_t>> &nodes = tree.levels[lev];
        std::vector<std::vector<int64_t>> next;
        uint32_t i = 0;
        for (; i + 1 < nodes.size(); i += 2) {
            std::vector<int64_t> A = polyMul(ctx, cur[i], nodePoly(tree, lev, i + 1));
            std::vector<int64_t> B = polyMul(ctx, cur[i + 1], nodePoly(tree, lev, i));
            uint32_t m = A.size() > B.size() ? A.size() : B.size();
            std::vector<int64_t> s(m, 0);
            for (uint32_t k = 0; k < m; k++) {
                int64_t x = k < A.size() ? A[k] : 0;
                int64_t y = k < B.size() ? B[k] : 0;
                s[k] = (x + y) % prime;
            }
            next.push_back(std::move(s));
        }
        if (i < nodes.size()) { next.push_back(cur[i]); }
        cur = std::move(next);
    }
    return cur[0];
}

std::vector<int64_t> lagrangeInterpLarge(
    NTTCTX &ctx,
    const LagBasisLarge &basis,
    const std::vector<int64_t> &ys
) {
    int64_t prime = (int64_t)ctx.prime;
    uint32_t n = basis.tree.n;
    std::vector<int64_t> c(n);
    for (uint32_t i = 0; i < n; i++) {
        c[i] = ((int64_t)liftToUint(ys[i], ctx.prime) * basis.dinv[i]) % prime;
    }
    std::vector<int64_t> ret = polyCombineOnTree(ctx, basis.tree, c);
    if (ret.size() > n) { ret.resize(n); }
    return ret;
}
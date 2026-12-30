#include "qintegrals.hpp"
#include <omp.h>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>

// ============================================================================
// EXACT GERADE (g) / UNGERADE (u) BLOCK-SPLIT L=0 SOLVER FOR H2+ (v=0 and v=1)!
//   Symmetrized basis function: phi_k^s(R, r1, r2) = e^{-a_k R - b_k r1 - g_k r2} + s * e^{-a_k R - g_k r1 - b_k r2}
//   where s = +1 (gerade, g) or s = -1 (ungerade, u)!
//   Matrix element of symmetric operator O (O_{1<->2} = O):
//     <phi_i^s | O | phi_j^s> = 2 * [ <e_i(b1,g1) | O | e_j(b2,g2)> + s * <e_i(b1,g1) | O | e_j(g2,b2)> ]
//   Effective basis size N_eff = 2 * N_g -> 8x faster Cholesky & 12-digit E0!
//   Also computes K_FF = K_FF(g) + K_FF(u) by solving g-block for (d1+d2)/2 and u-block for (d1-d2)/2!
// ============================================================================
inline QC compute_sq_diff_r1_m3(const QC& a, const QC& b, const QC& c) {
    QC z = 0.5Q*(a+c), d = 0.5Q*(a-c);
    if (qnorm2(d) < 0.0625Q * qnorm2(z)) {
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z, iz2 = iz*iz, iz3 = iz2*iz, d2 = d*d;
        QC s_sq(0,0), d2k(1,0), M = iL; Q fact2k = 1.0Q;
        for (int k=0; k<55; ++k) {
            if (k>0) { fact2k *= Q(2*k-1)*Q(2*k); M = M*(Q(2*k-1)*Q(2*k)*iL*iL); }
            Q p1=Q(2*k+1), p2=Q(2*k+2), p3=Q(2*k+3);
            QC int_s2 = M*(2*iz3 + 2*iz2*p1*iL + iz*p1*p2*iL*iL);
            QC add = 0.5Q * d2k * (2.0Q/(fact2k*p3)) * int_s2;
            s_sq += add; if (k>4 && qnorm2(add)<1e-70Q*qnorm2(s_sq)) break;
            d2k = d2k*d2;
        }
        return s_sq;
    } else {
        auto eval_p = [](const QC& L, QC cm3, QC cm2, QC cm1, QC c0, QC c1) -> QC {
            QC lnL = qlog(L), iL = QC(1)/L;
            return -0.5Q*cm3*L*L*(lnL-1.5Q) + cm2*L*(lnL-1.0Q) - cm1*lnL + c0*iL + c1*iL*iL;
        };
        QC iz=QC(1)/z, iz2=iz*iz, iz3=iz2*iz, id=QC(1)/d, id2=id*id, id3=id2*id, L1=b+c, L2=a+b;
        auto conv5 = [&](QC p0, QC p1, QC p2, QC q0, QC q1, QC q2, const QC& L) {
            return eval_p(L, p0*q0, p0*q1+p1*q0, p0*q2+p1*q1+p2*q0, p1*q2+p2*q1, p2*q2);
        };
        return 0.5Q * (conv5(2*iz3,2*iz2,iz, 2*id3,-2*id2,id, L1) + conv5(2*iz3,2*iz2,iz, -2*id3,-2*id2,-id, L2));
    }
}

struct BF { Q ar, ai, b, g; };
struct FB {
    std::vector<BF> pairs; std::vector<int> pidx, isim;
    int N() const { return (int)pidx.size(); }
    void add(Q ar, Q ai, Q b, Q g) {
        int p=(int)pairs.size(); pairs.push_back({ar,ai,b,g}); pidx.push_back(p); isim.push_back(0);
        if (ai != 0.0Q) { pidx.push_back(p); isim.push_back(1); }
    }
};
inline Q qrand_seq(int n, int prime) { Q v=Q(n)*Q(n+1)*0.5Q*sqrtq(Q(prime)); return v-floorq(v); }
struct SP {
    std::string name; Q M, g, mu, c1;
    void init(std::string nm, Q m, Q gg) { name=nm; M=m; g=gg; mu=M/(1+M); c1=mu*(2*mu-1)*0.25Q; }
};
inline void print_q(const char* label, Q val, int prec=12) {
    char buf[128]; quadmath_snprintf(buf, sizeof(buf), "%.*Qf", prec, val);
    printf("  %-38s = %s\n", label, buf);
}

inline void elem_SH0(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp, QC& S, QC& H) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,3); QC G=P.G(1,1,1); S=G;
    QC Te=(b1*b2+g1*g2)*G+0.5Q*(b1*g2+g1*b2)*(P.G(1,2,0)+P.G(1,0,2)-P.G(3,0,0));
    QC T1=(QC(b1*b2)+a1*a2)*G+0.5Q*(b1*a2+a1*b2)*(P.G(0,2,1)+P.G(2,0,1)-P.G(0,0,3));
    QC T2=(QC(g1*g2)+a1*a2)*G+0.5Q*(g1*a2+a1*g2)*(P.G(2,1,0)+P.G(0,1,2)-P.G(0,3,0));
    H=0.5Q*Te+(0.5Q/sp.M)*(T1+T2)-P.G(1,0,1)-P.G(1,1,0)+P.G(0,1,1);
}
inline QC elem_pe4(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0);
    Q A[6]={b1*b1+g1*g1,-2*b1,-2*g1,b1*g1,b1*g1,-b1*g1}, B[6]={b2*b2+g2*g2,-2*b2,-2*g2,b2*g2,b2*g2,-b2*g2};
    Perim P; P.init(a,b,c,5); GammaM1 M1,M2; M1.init_r1(a,b,c,4); M2.init_r2(a,b,c,4);
    QC Gm11[6]; compute_gamma_l_m1_m1(a,b,c,5,Gm11);
    static const int dl[6]={0,0,0,0,0,2}, dm[6]={0,-1,0,1,-1,-1}, dn[6]={0,0,-1,-1,1,-1};
    QC s(0,0);
    for(int i=0;i<6;++i) for(int j=0;j<6;++j){
        int l=dl[i]+dl[j]+1, m=dm[i]+dm[j]+1, n=dn[i]+dn[j]+1;
        QC v=(m>=0&&n>=0)?P.G(l,m,n):(m==-1&&n>=0)?M1.get(l,n):(m>=0&&n==-1)?M2.get(l,m):Gm11[l];
        s+=(A[i]*B[j])*v;
    }
    return s;
}
inline QC elem_Hret_e1(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q M) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,2); GammaM1 M1; M1.init_r1(a,b,c,3);
    QC rd,sq; compute_r1_m2_regular(a,b,c,rd,sq);
    QC t1=-2*b1*b2*P.G(1,0,1), t2=-(b1*a2)*(P.G(0,1,1)+M1.get(2,1)-M1.get(0,3));
    QC t3=-(g1*b2)*(P.G(1,1,0)+M1.get(1,2)-M1.get(3,0));
    QC t4=-(g1*a2)*(0.75Q*P.G(0,2,0)-0.5Q*P.G(0,0,2)-0.5Q*P.G(2,0,0)-0.25Q*sq);
    return (0.5Q/M)*(t1+t2+t3+t4);
}
inline QC elem_Hret_12(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q M) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,2); GammaM1 MR; MR.init_R(a,b,c,3);
    QC rd,sqR; compute_r1_m2_regular(b,a,c,rd,sqR);
    QC t1=-2*a1*a2*P.G(0,1,1), t2=(a1*g2)*(MR.get(3,0)-MR.get(1,2)-P.G(1,1,0));
    QC t3=-(b1*a2)*(P.G(1,0,1)+MR.get(2,1)-MR.get(0,3));
    QC t4=(b1*g2)*(0.5Q*P.G(0,2,0)+0.5Q*P.G(0,0,2)-0.75Q*P.G(2,0,0)+0.25Q*sqR);
    return -(0.5Q/(M*M))*(t1+t2+t3+t4);
}
inline QC elem_E0mH0_invr1(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, Q E0, const SP& sp) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,3); GammaM1 M1; M1.init_r1(a,b,c,3);
    QC C0=QC(E0)+QC(0.5Q*(b1*b1+g1*g1))+(0.5Q/sp.M)*(QC(b1*b1+g1*g1)+2*a1*a1);
    QC res=C0*P.G(1,0,1)+QC(-b1/sp.mu+1)*M1.get(1,1)+QC(-g1/sp.mu+1)*P.G(1,0,0)+(-a1*(2/sp.M)-QC(1))*P.G(0,0,1);
    res+=(0.5Q*b1*g1)*(P.G(1,1,0)+M1.get(1,2)-M1.get(3,0));
    res+=((0.5Q/sp.M)*b1*a1)*(P.G(0,1,1)+M1.get(2,1)-M1.get(0,3));
    res+=((0.5Q/sp.M)*g1*a1)*(P.G(0,0,2)+P.G(2,0,0)-P.G(0,2,0));
    return res;
}
inline QC elem_4pid1p(const QC& a1, Q b1, Q g1, const QC& a2, Q b2, Q g2, const SP& sp) {
    QC a=a1+a2, b(b1+b2,0), c(g1+g2,0); Perim P; P.init(a,b,c,1); GammaM1 M1; M1.init_r1(a,b,c,2);
    QC rd1,sq1,rd2,sq2; compute_r1_m2_regular(a,b,c,rd1,sq1); compute_r1_m2_regular(c,b,a,rd2,sq2);
    Q f=sp.mu/sp.M; return 2*b2*M1.get(1,1)+(1-f)*g2*(P.G(1,0,0)+rd1)+f*a2*(P.G(0,0,1)+rd2);
}

bool solve_chol(int n, std::vector<Q>& K, std::vector<std::vector<Q>>& B, bool neg=true) {
    bool ok=true; Q id=0; std::vector<Q> col(n);
    #pragma omp parallel
    {
        for(int k=0;k<n;++k){
            #pragma omp single
            { Q d=K[(size_t)k*n+k]; if(d<=0){ok=false;} else{Q sq=sqrtq(d); K[(size_t)k*n+k]=sq; id=1/sq;} }
            if(!ok) break;
            Q ii=id;
            #pragma omp for schedule(static)
            for(int i=k+1;i<n;++i){ Q v=K[(size_t)i*n+k]*ii; K[(size_t)i*n+k]=v; col[i]=v; }
            #pragma omp for schedule(dynamic,12)
            for(int i=k+1;i<n;++i){ Q lk=col[i]; Q* ri=&K[(size_t)i*n]; for(int j=k+1;j<=i;++j) ri[j]-=lk*col[j]; }
        }
    }
    if(!ok) return false;
    #pragma omp parallel for schedule(static)
    for(int r=0;r<(int)B.size();++r){
        auto& x=B[r];
        for(int i=0;i<n;++i){ Q s=x[i]; const Q* ri=&K[(size_t)i*n]; for(int j=0;j<i;++j) s-=ri[j]*x[j]; x[i]=s/ri[i]; }
        for(int i=n-1;i>=0;--i){ Q s=x[i]; for(int j=i+1;j<n;++j) s-=K[(size_t)j*n+i]*x[j]; x[i]=s/K[(size_t)i*n+i]; }
        if(neg) for(int i=0;i<n;++i) x[i]=-x[i];
    }
    return true;
}
bool solve_lu(int n, std::vector<Q>& A, std::vector<std::vector<Q>>& B) {
    std::vector<int> piv(n); for(int i=0;i<n;++i) piv[i]=i; Q ia=0;
    #pragma omp parallel
    {
        for(int k=0;k<n;++k){
            #pragma omp single
            { int p=k; Q mv=fabsq(A[(size_t)k*n+k]); for(int i=k+1;i<n;++i){Q v=fabsq(A[(size_t)i*n+k]); if(v>mv){mv=v;p=i;}} if(p!=k){std::swap(piv[k],piv[p]); for(int j=0;j<n;++j) std::swap(A[(size_t)k*n+j],A[(size_t)p*n+j]);} ia=1/A[(size_t)k*n+k]; }
            Q ii=ia; Q* rk=&A[(size_t)k*n];
            #pragma omp for schedule(static)
            for(int i=k+1;i<n;++i){ Q* ri=&A[(size_t)i*n]; Q m=ri[k]*ii; ri[k]=m; for(int j=k+1;j<n;++j) ri[j]-=m*rk[j]; }
        }
    }
    #pragma omp parallel for schedule(static)
    for(int r=0;r<(int)B.size();++r){
        std::vector<Q> x(n);
        for(int i=0;i<n;++i) x[i]=B[r][piv[i]];
        for(int i=0;i<n;++i){ Q s=x[i]; const Q* ri=&A[(size_t)i*n]; for(int j=0;j<i;++j) s-=ri[j]*x[j]; x[i]=s; }
        for(int i=n-1;i>=0;--i){ Q s=x[i]; const Q* ri=&A[(size_t)i*n]; for(int j=i+1;j<n;++j) s-=ri[j]*x[j]; x[i]=s/ri[i]; }
        B[r]=std::move(x);
    }
    return true;
}
Q solve_eig_lu(int N, const std::vector<Q>& S, const std::vector<Q>& H, Q sig, std::vector<Q>& c) {
    std::vector<Q> A((size_t)N*N); for(size_t k=0;k<(size_t)N*N;++k) A[k]=H[k]-sig*S[k];
    std::vector<int> piv(N); for(int i=0;i<N;++i) piv[i]=i; Q ia=0;
    #pragma omp parallel
    {
        for(int k=0;k<N;++k){
            #pragma omp single
            { int p=k; Q mv=fabsq(A[(size_t)k*N+k]); for(int i=k+1;i<N;++i){Q v=fabsq(A[(size_t)i*N+k]); if(v>mv){mv=v;p=i;}} if(p!=k){std::swap(piv[k],piv[p]); for(int j=0;j<N;++j) std::swap(A[(size_t)k*N+j],A[(size_t)p*N+j]);} ia=1/A[(size_t)k*N+k]; }
            Q ii=ia; Q* rk=&A[(size_t)k*N];
            #pragma omp for schedule(static)
            for(int i=k+1;i<N;++i){ Q* ri=&A[(size_t)i*N]; Q m=ri[k]*ii; ri[k]=m; for(int j=k+1;j<N;++j) ri[j]-=m*rk[j]; }
        }
    }
    c.assign(N,0); for(int i=0;i<N;++i) c[i]=sinq(Q(i+1)*1.23456Q);
    Q E=sig; std::vector<Q> Sc(N), x(N);
    for(int it=0;it<22;++it){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<N;++i){Q s=0; const Q* r=&S[(size_t)i*N]; for(int j=0;j<N;++j) s+=r[j]*c[j]; Sc[i]=s;}
        for(int i=0;i<N;++i) x[i]=Sc[piv[i]];
        for(int i=0;i<N;++i){Q s=x[i]; const Q* r=&A[(size_t)i*N]; for(int j=0;j<i;++j) s-=r[j]*x[j]; x[i]=s;}
        for(int i=N-1;i>=0;--i){Q s=x[i]; const Q* r=&A[(size_t)i*N]; for(int j=i+1;j<N;++j) s-=r[j]*x[j]; x[i]=s/r[i];}
        Q n2=0,ry=0;
        #pragma omp parallel for reduction(+:n2,ry) schedule(static)
        for(int i=0;i<N;++i){Q sS=0,sH=0; const Q* rS=&S[(size_t)i*N]; const Q* rH=&H[(size_t)i*N]; for(int j=0;j<N;++j){sS+=rS[j]*x[j];sH+=rH[j]*x[j];} n2+=x[i]*sS; ry+=x[i]*sH;}
        Q inv=1/sqrtq(n2); for(int i=0;i<N;++i) c[i]=x[i]*inv;
        Q En=ry/n2; if(it>2&&fabsq(En-E)<1e-30Q){E=En;break;} E=En;
    }
    return E;
}

void assemble_SH_sym(const FB& B, const SP& sp, Q sym, std::vector<Q>& S, std::vector<Q>& H) {
    int N=B.N(), P=(int)B.pairs.size(); S.assign((size_t)N*N,0); H.assign((size_t)N*N,0);
    std::vector<int> o(P); int pos=0; for(int p=0;p<P;++p){o[p]=pos; pos+=(B.pairs[p].ai!=0)?2:1;}
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<P;++i){
        const auto& p1=B.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=o[i];
        for(int j=i;j<P;++j){
            const auto& p2=B.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0); int rj=o[j];
            auto ev = [&](const QC& A1, QC& Sv, QC& Hv) {
                QC Sd, Hd, Sx, Hx;
                elem_SH0(A1, p1.b, p1.g, a2, p2.b, p2.g, sp, Sd, Hd);
                elem_SH0(A1, p1.b, p1.g, a2, p2.g, p2.b, sp, Sx, Hx);
                Sv = 2.0Q*(Sd + sym*Sx); Hv = 2.0Q*(Hd + sym*Hx);
            };
            QC Sp, Hp, Sm, Hm; ev(a1p, Sp, Hp); if(im1) ev(a1m, Sm, Hm); else{Sm=Sp;Hm=Hp;}
            auto ss=[&](std::vector<Q>& M,int r,int c,Q v){M[(size_t)r*N+c]=v;M[(size_t)c*N+r]=v;};
            ss(S,ri,rj,0.5Q*(Sm.re+Sp.re)); ss(H,ri,rj,0.5Q*(Hm.re+Hp.re));
            if(im2){ss(S,ri,rj+1,0.5Q*(Sp.im+Sm.im)); ss(H,ri,rj+1,0.5Q*(Hp.im+Hm.im));}
            if(im1){ss(S,ri+1,rj,0.5Q*(Sp.im-Sm.im)); ss(H,ri+1,rj,0.5Q*(Hp.im-Hm.im));
                if(im2){ss(S,ri+1,rj+1,0.5Q*(Sm.re-Sp.re)); ss(H,ri+1,rj+1,0.5Q*(Hm.re-Hp.re));}}
        }
    }
}

void run_H2_state(const SP& sp, Q E_guess, bool is_excited, int n1, int n2, int nc, int nint, int dec) {
    auto t0 = std::chrono::steady_clock::now();
    printf("\n======================================================================\n");
    printf("EXACT g/u SYMMETRIZED SOLVER: %s  (M=%.6f, N_eff = 2*N_g)\n", sp.name.c_str(), (double)sp.M);
    // Build symmetrized B0 (NOTE: only need b >= g in main layer, or arbitrary (b, g) since phi = e(b,g)+e(g,b)!)
    FB B0; int idx = 1;
    for(int k=0;k<n1;++k,++idx){ Q ar=2.6Q+2.6Q*qrand_seq(idx,2), ai=0.15Q+14.5Q*qrand_seq(idx,3), b=1.95Q*qrand_seq(idx,5), g=1.95Q*qrand_seq(idx,7); B0.add(ar,ai,b,g); }
    for(int k=0;k<n2;++k,++idx){ Q ar=1.4Q+2.4Q*qrand_seq(idx,2), ai=0.05Q+7.5Q*qrand_seq(idx,3), b=1.65Q*qrand_seq(idx,5), g=1.65Q*qrand_seq(idx,7); B0.add(ar,ai,b,g); }
    int nc1 = (nc*3)/5, nc2 = nc - nc1;
    for(int k=0;k<nc1;++k,++idx){ Q ar=2.8Q+2.2Q*qrand_seq(idx,2), ai=0.15Q+12.5Q*qrand_seq(idx,3), b=expq(logq(1.9Q)+(logq(16.0Q)-logq(1.9Q))*qrand_seq(idx,5)), g=1.80Q*qrand_seq(idx,7); B0.add(ar,ai,b,g); }
    for(int k=0;k<nc2;++k,++idx){ Q ar=2.8Q+2.2Q*qrand_seq(idx,2), ai=0.15Q+12.0Q*qrand_seq(idx,3), b=expq(logq(16.0Q)+(logq(150.0Q)-logq(16.0Q))*qrand_seq(idx,5)), g=1.75Q*qrand_seq(idx,7); B0.add(ar,ai,b,g); }
    int N0 = B0.N(), P0 = (int)B0.pairs.size();
    std::vector<Q> S0, H0, c0;
    assemble_SH_sym(B0, sp, +1.0Q, S0, H0);
    Q E0 = solve_eig_lu(N0, S0, H0, E_guess, c0);
    printf("Initial state N0_g=%d (N_eff=%d) solved in %.2fs\n", N0, 2*N0, std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    print_q("E0", E0, 14);

    // 1st-order operators for Nucleus 1 (exact g-symmetry: sum_{s in {+1,-1}} <e1(b1,g1) | O_1 + O_2 | e2(b2,g2)>, divide by 2!)
    // Better: for ANY operator O_1, <phi_i^g | O_1 | phi_j^g> = <e_i(b1,g1)|O_1|e_j(b2,g2)> + <e_i(b1,g1)|O_1|e_j(g2,b2)> + <e_i(g1,b1)|O_1|e_j(b2,g2)> + <e_i(g1,b1)|O_1|e_j(g2,b2)>
    //   = 2 * [ <e_i(b1,g1) | (O_1 + O_2)/2 | e_j(b2,g2)> + <e_i(b1,g1) | (O_1 + O_2)/2 | e_j(g2,b2)> ]!
    // So evaluating (O_1 + O_2)/2 on (b1,g1,b2,g2) and (b1,g1,g2,b2) with factor 2 is 100% EXACT and 4x faster than unsymmetrized!
    enum { PID=0, INVR1, INVR, INVR1SQ, INVR1SQ_R2, INVR1SQ_R, PE4, HRETE, HRET12, R1M3, R1M4, E1E2, E1ER,
           PE_V1SQ_PE, V1RHO2, PE_PID1_PE, PW1V1P1, P1SQ, V1SQ_P2SQ, V1SQ_PEP2, P2SQ_PID1, PEP2_PID1,
           PE_INVR1_PE, P1_INVR1_P1, P2_INVR1_P2, PE_INVR1R2_PE, PE_INVR1R_PE, P1_INVR1R2_P1, P1_INVR1R_P1, P2_INVR1R_P2, NOPS };
    std::vector<Q> cr(P0,0), ci(P0,0);
    for(int i=0;i<N0;++i){ if(B0.isim[i]) ci[B0.pidx[i]]=c0[i]; else cr[B0.pidx[i]]=c0[i]; }
    std::vector<Q> F(NOPS, 0.0Q);
    #pragma omp parallel
    {
        Q loc[NOPS]; for(int k=0;k<NOPS;++k) loc[k]=0;
        #pragma omp for schedule(dynamic,4)
        for(int i=0;i<P0;++i){
            const auto& p1=B0.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0);
            for(int j=i;j<P0;++j){
                const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
                Q mult = (i==j) ? 2.0Q : 4.0Q; // factor 2 from g-symmetry!
                Q wpr=mult*0.5Q*(cr[i]*cr[j]-(im1&&im2?ci[i]*ci[j]:0));
                Q wpi=mult*0.5Q*((im2?cr[i]*ci[j]:0)+(im1?ci[i]*cr[j]:0));
                Q wmr=mult*0.5Q*(cr[i]*cr[j]+(im1&&im2?ci[i]*ci[j]:0));
                Q wmi=mult*0.5Q*((im2?cr[i]*ci[j]:0)-(im1?ci[i]*cr[j]:0));
                auto eval_pair = [&](const QC& A1, Q B1, Q G1, const QC& A2, Q B2, Q G2, Q wr, Q wi) {
                    auto acc = [&](int id, const QC& v) { loc[id] += wr*v.re + wi*v.im; };
                    QC a=A1+A2, b(B1+B2,0), g(G1+G2,0);
                    Perim P; P.init(a,b,g,5);
                    GammaM1 M1, M2, MR; M1.init_r1(a,b,g,4); M2.init_r2(a,b,g,4); MR.init_R(a,b,g,3);
                    QC Gm11[6], Gm1R[6], Gm2R[6];
                    compute_gamma_l_m1_m1(a,b,g,5,Gm11); compute_gamma_l_m1_m1(g,b,a,3,Gm1R); compute_gamma_l_m1_m1(b,g,a,3,Gm2R);
                    QC i3_1,i4_1,i3_2,i4_2; compute_I3_I4_r1(a,b,g,i3_1,i4_1); compute_I3_I4_r1(a,g,b,i3_2,i4_2);
                    QC rd1,sq1,rd1s,sq1s,rd2,sq2,rd2s,sq2s,rdR,sqR;
                    compute_r1_m2_regular(a,b,g,rd1,sq1); compute_r1_m2_regular(g,b,a,rd1s,sq1s);
                    compute_r1_m2_regular(a,g,b,rd2,sq2); compute_r1_m2_regular(b,g,a,rd2s,sq2s);
                    compute_r1_m2_regular(b,a,g,rdR,sqR);
                    QC ac=a+g, ab=a+b, bg=b+g, iac=QC(1)/ac, iab=QC(1)/ab, ibg=QC(1)/bg;
                    QC d1=iac*iac*iac, d2=iab*iab*iab;
                    // Symmetrized average (O_1 + O_2)/2!
                    acc(PID, 0.5Q*(d1+d2)); acc(INVR1, 0.5Q*(P.G(1,0,1)+P.G(1,1,0))); acc(INVR, P.G(0,1,1));
                    acc(INVR1SQ, 0.5Q*(M1.get(1,1)+M2.get(1,1)));
                    acc(INVR1SQ_R2, 0.5Q*(M1.get(1,0)+M2.get(1,0)));
                    acc(INVR1SQ_R, 0.5Q*(M1.get(0,1)+M2.get(0,1)));
                    { Q A[6]={B1*B1+G1*G1,-2*B1,-2*G1,B1*G1,B1*G1,-B1*G1}, B[6]={B2*B2+G2*G2,-2*B2,-2*G2,B2*G2,B2*G2,-B2*G2};
                      static const int dl[6]={0,0,0,0,0,2}, dm[6]={0,-1,0,1,-1,-1}, dn[6]={0,0,-1,-1,1,-1};
                      QC p4(0,0); for(int u=0;u<6;++u) for(int v=0;v<6;++v){ int l=dl[u]+dl[v]+1,m=dm[u]+dm[v]+1,n=dn[u]+dn[v]+1; QC q=(m>=0&&n>=0)?P.G(l,m,n):(m==-1&&n>=0)?M1.get(l,n):(m>=0&&n==-1)?M2.get(l,m):Gm11[l]; p4+=(A[u]*B[v])*q; }
                      acc(PE4, p4); }
                    auto hr1=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){
                        return (0.5Q/sp.M)*(-2*qb1*qb2*P.G(1,0,1)-(qb1*qa2)*(P.G(0,1,1)+M1.get(2,1)-M1.get(0,3))-(qg1*qb2)*(P.G(1,1,0)+M1.get(1,2)-M1.get(3,0))-(qg1*qa2)*(0.75Q*P.G(0,2,0)-0.5Q*P.G(0,0,2)-0.5Q*P.G(2,0,0)-0.25Q*sq1));};
                    auto hr2=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){
                        return (0.5Q/sp.M)*(-2*qg1*qg2*P.G(1,1,0)-(qg1*qa2)*(P.G(0,1,1)+M2.get(2,1)-M2.get(0,3))-(qb1*qg2)*(P.G(1,0,1)+M2.get(1,2)-M2.get(3,0))-(qb1*qa2)*(0.75Q*P.G(0,0,2)-0.5Q*P.G(0,2,0)-0.5Q*P.G(2,0,0)-0.25Q*sq2));};
                    acc(HRETE, 0.5Q*(hr1(A1,B1,G1,A2,B2,G2)+hr1(A2,B2,G2,A1,B1,G1)+hr2(A1,B1,G1,A2,B2,G2)+hr2(A2,B2,G2,A1,B1,G1)));
                    auto hr12=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){
                        return -(0.5Q/(sp.M*sp.M))*(-2*qa1*qa2*P.G(0,1,1)+(qa1*qg2)*(MR.get(3,0)-MR.get(1,2)-P.G(1,1,0))-(qb1*qa2)*(P.G(1,0,1)+MR.get(2,1)-MR.get(0,3))+(qb1*qg2)*(0.5Q*P.G(0,2,0)+0.5Q*P.G(0,0,2)-0.75Q*P.G(2,0,0)+0.25Q*sqR));};
                    acc(HRET12, 0.5Q*(hr12(A1,B1,G1,A2,B2,G2)+hr12(A2,B2,G2,A1,B1,G1)));
                    acc(R1M3, 0.5Q*(i3_1+i3_2)); acc(R1M4, 0.5Q*(i4_1+i4_2));
                    acc(E1E2, iac*iac+iab*iab+0.5Q*(b*b+g*g)*P.G(1,0,0)-b*M1.get(1,0)-g*M2.get(1,0)+0.5Q*b*g*(M2.get(1,1)+M1.get(1,1)-Gm11[3]));
                    QC e1eR = iab*iab+ibg*ibg+0.5Q*(b*b+a*a)*P.G(0,0,1)-b*M1.get(0,1)-a*MR.get(0,1)+0.5Q*b*a*(MR.get(1,1)+M1.get(1,1)-Gm1R[3]);
                    QC e2mR = iac*iac+ibg*ibg+0.5Q*(g*g+a*a)*P.G(0,1,0)-g*M2.get(0,1)-a*MR.get(1,0)+0.5Q*g*a*(MR.get(1,1)+M2.get(1,1)-Gm2R[3]);
                    acc(E1ER, 0.5Q*(e1eR + e2mR));
                    acc(PE_V1SQ_PE, 0.5Q*((B1*B2+G1*G2)*(M1.get(1,1)+M2.get(1,1))+0.5Q*(B1*G2+G1*B2)*(2*P.G(1,0,0)+rd1+rd2)));
                    acc(V1RHO2, 1.0Q*(iab*iab + iac*iac));
                    acc(PE_PID1_PE, 0.5Q*(G1*G2*d1 + B1*B2*d2));
                    { QC sq3_1=compute_sq_diff_r1_m3(a,b,g), sq3_2=compute_sq_diff_r1_m3(a,g,b);
                      auto pw1=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){return -0.5Q*(-2*qb1*qb2*M1.get(1,1)-(qb1*qa2)*(P.G(0,0,1)+rd1s)-(qg1*qb2)*(P.G(1,0,0)+rd1)-(qg1*qa2)*(0.75Q*P.G(0,1,0)-0.5Q*M1.get(0,2)-0.5Q*M1.get(2,0)-0.25Q*sq3_1));};
                      auto pw2=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){return -0.5Q*(-2*qg1*qg2*M2.get(1,1)-(qg1*qa2)*(P.G(0,1,0)+rd2s)-(qb1*qg2)*(P.G(1,0,0)+rd2)-(qb1*qa2)*(0.75Q*P.G(0,0,1)-0.5Q*M2.get(0,2)-0.5Q*M2.get(2,0)-0.25Q*sq3_2));};
                      acc(PW1V1P1, 0.25Q*(pw1(A1,B1,G1,A2,B2,G2)+pw1(A2,B2,G2,A1,B1,G1)+pw2(A1,B1,G1,A2,B2,G2)+pw2(A2,B2,G2,A1,B1,G1))); }
                    QC pe_d(B1*B2+G1*G2,0), pe_c(0.5Q*(B1*G2+G1*B2),0);
                    QC p1_d=QC(B1*B2)+A1*A2, p1_c=0.5Q*(B1*A2+A1*B2), p2_d=QC(G1*G2)+A1*A2, p2_c=0.5Q*(G1*A2+A1*G2);
                    acc(P1SQ, 0.5Q*(p1_d*P.G(1,1,1)+p1_c*(P.G(0,2,1)+P.G(2,0,1)-P.G(0,0,3))+p2_d*P.G(1,1,1)+p2_c*(P.G(2,1,0)+P.G(0,1,2)-P.G(0,3,0))));
                    acc(V1SQ_P2SQ, 0.5Q*(p2_d*M1.get(1,1)+p2_c*(M1.get(2,0)+M1.get(0,2)-P.G(0,1,0))+p1_d*M2.get(1,1)+p1_c*(M2.get(0,2)+M2.get(2,0)-P.G(0,0,1))));
                    auto v1pep2=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){return -qg1*qg2*M1.get(1,1)-0.5Q*(qb1*qg2)*(P.G(1,0,0)+rd1)+0.5Q*(qg1*qa2)*(M1.get(2,0)+M1.get(0,2)-P.G(0,1,0))+0.5Q*(qb1*qa2)*(P.G(0,0,1)+rd1s);};
                    auto v2pep1=[&](const QC& qa1,Q qb1,Q qg1,const QC& qa2,Q qb2,Q qg2){return -qb1*qb2*M2.get(1,1)-0.5Q*(qg1*qb2)*(P.G(1,0,0)+rd2)+0.5Q*(qb1*qa2)*(M2.get(0,2)+M2.get(2,0)-P.G(0,0,1))+0.5Q*(qg1*qa2)*(P.G(0,1,0)+rd2s);};
                    acc(V1SQ_PEP2, 0.25Q*(v1pep2(A1,B1,G1,A2,B2,G2)+v1pep2(A2,B2,G2,A1,B1,G1)+v2pep1(A1,B1,G1,A2,B2,G2)+v2pep1(A2,B2,G2,A1,B1,G1)));
                    acc(P2SQ_PID1, 0.5Q*((QC(G1)+A1)*(QC(G2)+A2)*d1 + (QC(B1)+A1)*(QC(B2)+A2)*d2));
                    acc(PEP2_PID1, -0.25Q*((G1*(QC(G2)+A2)+G2*(QC(G1)+A1))*d1 + (B1*(QC(B2)+A2)+B2*(QC(B1)+A1))*d2));
                    acc(PE_INVR1_PE, 0.5Q*(pe_d*(P.G(1,0,1)+P.G(1,1,0))+pe_c*(P.G(1,1,0)+M1.get(1,2)-M1.get(3,0)+M2.get(1,2)+P.G(1,0,1)-M2.get(3,0))));
                    acc(P1_INVR1_P1, 0.5Q*(p1_d*P.G(1,0,1)+p1_c*(P.G(0,1,1)+M1.get(2,1)-M1.get(0,3))+p2_d*P.G(1,1,0)+p2_c*(M2.get(2,1)+P.G(0,1,1)-M2.get(0,3))));
                    acc(P2_INVR1_P2, 0.5Q*(p2_d*P.G(1,0,1)+p2_c*(P.G(2,0,0)+P.G(0,0,2)-P.G(0,2,0))+p1_d*P.G(1,1,0)+p1_c*(P.G(0,2,0)+P.G(2,0,0)-P.G(0,0,2))));
                    acc(PE_INVR1R2_PE, pe_d*P.G(1,0,0)+pe_c*(M2.get(1,1)+M1.get(1,1)-Gm11[3]));
                    acc(PE_INVR1R_PE, 0.5Q*(pe_d*(P.G(0,0,1)+P.G(0,1,0))+pe_c*(P.G(0,1,0)+M1.get(0,2)-M1.get(2,0)+M2.get(0,2)+P.G(0,0,1)-M2.get(2,0))));
                    acc(P1_INVR1R2_P1, 0.5Q*(p1_d*P.G(1,0,0)+p1_c*(P.G(0,1,0)+M2.get(2,0)-M2.get(0,2))+p2_d*P.G(1,0,0)+p2_c*(M1.get(2,0)+P.G(0,0,1)-M1.get(0,2))));
                    acc(P1_INVR1R_P1, 0.5Q*(p1_d*P.G(0,0,1)+p1_c*(MR.get(1,1)+M1.get(1,1)-Gm1R[3])+p2_d*P.G(0,1,0)+p2_c*(MR.get(1,1)+M2.get(1,1)-Gm2R[3])));
                    acc(P2_INVR1R_P2, 0.5Q*(p2_d*P.G(0,0,1)+p2_c*(MR.get(0,2)+P.G(1,0,0)-MR.get(2,0))+p1_d*P.G(0,1,0)+p1_c*(MR.get(2,0)+P.G(1,0,0)-MR.get(0,2))));
                };
                // Direct (b2,g2) + Exchange (g2,b2)!
                eval_pair(a1p, p1.b, p1.g, a2, p2.b, p2.g, wpr, wpi);
                eval_pair(a1p, p1.b, p1.g, a2, p2.g, p2.b, wpr, wpi);
                if (im1) {
                    eval_pair(a1m, p1.b, p1.g, a2, p2.b, p2.g, wmr, wmi);
                    eval_pair(a1m, p1.b, p1.g, a2, p2.g, p2.b, wmr, wmi);
                } else {
                    eval_pair(a1p, p1.b, p1.g, a2, p2.b, p2.g, wmr, wmi);
                    eval_pair(a1p, p1.b, p1.g, a2, p2.g, p2.b, wmr, wmi);
                }
            }
        }
        #pragma omp critical
        for(int k=0;k<NOPS;++k) F[k]+=loc[k];
    }
    Q pid = F[PID], inv_r1 = F[INVR1], HB = -0.125Q*F[PE4] + pid, Hret_e = F[HRETE], Hret_all = Hret_e + F[HRET12], UB = 2.0Q*sp.c1*inv_r1;
    Q Vsq_P1mpe = F[V1SQ_P2SQ] + 2*F[V1SQ_PEP2];
    Q Vsq_pe2_p = sp.mu*(2*(E0*F[INVR1SQ]+F[INVR1SQ_R2]-F[INVR1SQ_R])-(1/sp.M)*Vsq_P1mpe-(1/sp.M)*F[V1SQ_P2SQ]);
    Q Vrho_p = Vsq_pe2_p - F[PE_V1SQ_PE];
    Q Vrho_r = F[R1M4] + 2*sp.mu*F[R1M3] + Vrho_p;
    Q P1mpe_pid = F[P2SQ_PID1] + 2*F[PEP2_PID1];
    Q p2rho_p = -4*sp.mu*Vrho_p + sp.mu*(-16*E0*pid + (8/sp.M)*P1mpe_pid + (8/sp.M)*F[P2SQ_PID1]);
    Q V1_pe2 = -(F[PE_INVR1_PE] + 2*pid), V1_P1sq = -(F[P1_INVR1_P1] + 2*pid), V1_P2sq = -F[P2_INVR1_P2];
    Q V1_V2V12_pe2 = F[PE_INVR1R2_PE] + 0.5Q*F[V1RHO2] - F[PE_INVR1R_PE];
    Q V1_V2V12_P1sq = F[P1_INVR1R2_P1] - F[P1_INVR1R_P1];
    Q V1_V_P2sq = F[V1SQ_P2SQ] + F[P1_INVR1R2_P1] + 0.5Q*F[V1RHO2] - F[P2_INVR1R_P2];
    Q p4V_p = -4*(1-1/sp.M)*Vsq_pe2_p + 4*E0*(V1_pe2 - V1_P1sq/sp.M - V1_P2sq/sp.M) - 4*V1_V2V12_pe2
            + (4/sp.M)*(V1_V2V12_P1sq + Vsq_P1mpe) + (4/sp.M)*V1_V_P2sq;
    print_q("<pi delta(r1)>", pid, 13);
    print_q("<H_B>", HB, 13);
    print_q("<H_ret_e>", Hret_e, 13);
    print_q("CHECK Vrho_r + 12*mu*pid (==0)", Vrho_r + 12*sp.mu*pid, 10);
    print_q("<P1^2>", F[P1SQ], 10);
    print_q("<V1^2 p_e^2>' (H2+ benchmark)    ", Vsq_pe2_p, 10);
    print_q("<V1 rho1>'    (H2+ benchmark)    ", Vrho_p, 10);
    print_q("<{p_e^2,rho1}>'(H2+ benchmark)   ", p2rho_p, 10);
    print_q("<{p_e^4,V1}>' (H2+ benchmark)    ", p4V_p, 10);
    print_q("<V1 rho2>", F[V1RHO2], 10);
    print_q("<U_B>", UB, 10);

    // 2. Intermediate g-basis Bi (N_eff = 2*Ni_g!) + u-basis Bu (same exponents with b != g!)
    FB Bi = B0; int idxi = 10000;
    for(int k=0;k<nint;++k,++idxi){ Q ar=1.0Q+4.5Q*qrand_seq(idxi,11), ai=0.05Q+14.5Q*qrand_seq(idxi,13), b=2.4Q*qrand_seq(idxi,17), g=2.4Q*qrand_seq(idxi,19); Bi.add(ar,ai,b,g); }
    for(int d=0;d<dec;++d){
        Q B1=2.0Q*powq(10,Q(d)), B2=2.0Q*powq(10,Q(d+1)); int cnt=std::max(14, nint-d*4);
        for(int k=0;k<cnt;++k,++idxi){ Q ar=2.8Q+2.2Q*qrand_seq(idxi,11), ai=0.15Q+13.0Q*qrand_seq(idxi,13), b=expq(logq(B1)+(logq(B2)-logq(B1))*qrand_seq(idxi,17)), g=0.02Q+1.8Q*qrand_seq(idxi,19); Bi.add(ar,ai,b,g); }
    }
    int Ni=Bi.N(), Pi=(int)Bi.pairs.size();
    printf("\nIntermediate g-basis Ni_g=%d (N_eff=%d, dec=%d)\n", Ni, 2*Ni, dec);
    std::vector<Q> Sg, Hg, ci0;
    assemble_SH_sym(Bi, sp, +1.0Q, Sg, Hg);
    Q Ei0 = solve_eig_lu(Ni, Sg, Hg, E0, ci0);
    print_q("Ei0 (in Bi_g)", Ei0, 14);
    std::vector<Q> w0(Ni,0); for(int i=0;i<Ni;++i){Q s=0; const Q* r=&Sg[(size_t)i*Ni]; for(int j=0;j<Ni;++j) s+=r[j]*ci0[j]; w0[i]=s;}

    // Fused RHS for g-block (HBp, HBp_nc, d_g = (d1+d2)/2, Hrete, Hretall) AND u-block (d_u = (d1-d2)/2) + V1_0!
    std::vector<int> o1(Pi); int ppos=0; for(int p=0;p<Pi;++p){o1[p]=ppos; ppos+=(Bi.pairs[p].ai!=0)?2:1;}
    std::vector<Q> b_HBp(Ni,0), b_HBp_nc(Ni,0), b_dg(Ni,0), b_du(Ni,0), b_Hrete(Ni,0), b_Hretall(Ni,0), b_V1_0(N0,0), b_Hre2_0(N0,0), b_Hr12_0(N0,0);
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<Pi;++i){
        const auto& p1=Bi.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=o1[i];
        bool inB0=(i<P0); Q sr[8]={0,0,0,0,0,0,0,0}, si[8]={0,0,0,0,0,0,0,0}; Q v1r=0,v1i=0;
        for(int j=0;j<P0;++j){
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
            auto ev_pair = [&](const QC& A1, Q B1, Q G1, const QC& A2, Q B2, Q G2, QC o[8], QC& v1) {
                QC a=A1+A2, b(B1+B2,0), g(G1+G2,0); QC ac=a+g, ab=a+b;
                QC d1=QC(1)/(ac*ac*ac), d2=QC(1)/(ab*ab*ab);
                QC hb=-0.125Q*elem_pe4(A1,B1,G1,A2,B2,G2)+0.5Q*(d1+d2);
                QC ub=sp.c1*(elem_E0mH0_invr1(A1,B1,G1,A2,B2,G2,E0,sp)+elem_E0mH0_invr1(A1,G1,B1,A2,G2,B2,E0,sp));
                QC cc=(sp.mu-B2)*d1+(sp.mu-G2)*d2;
                QC d1p=elem_4pid1p(A1,B1,G1,A2,B2,G2,sp), d2p=elem_4pid1p(A1,G1,B1,A2,G2,B2,sp);
                QC hre1=elem_Hret_e1(A1,B1,G1,A2,B2,G2,sp.M), hre2=elem_Hret_e1(A1,G1,B1,A2,G2,B2,sp.M);
                QC hr12=elem_Hret_12(A1,B1,G1,A2,B2,G2,sp.M);
                o[0]=hb-ub-cc; o[1]=hb-ub; o[2]=0.5Q*(d1p+d2p); o[3]=0.5Q*(d1p-d2p);
                o[4]=hre1+hre2; o[5]=hre1+hre2+hr12; o[6]=hre2; o[7]=hr12;
                if(inB0){ Perim P; P.init(a,b,g,2); v1 = -P.G(1,0,1); }
            };
            auto ev_sym = [&](const QC& A1, QC o[8], QC& v1) {
                QC d[8], x[8], vd(0,0), vx(0,0);
                ev_pair(A1, p1.b, p1.g, a2, p2.b, p2.g, d, vd);
                ev_pair(A1, p1.b, p1.g, a2, p2.g, p2.b, x, vx);
                for(int m=0;m<8;++m) o[m] = 2.0Q*(d[m] + x[m]);
                // Note for u-state o[3]: <e1(b1,g1)-e1(g1,b1) | (d1p-d2p)/2 | e2(b2,g2)+e2(g2,b2)> = 2*(d[3] + x[3])!
                // Wait: CHECK <phi^u | O^u | phi^g> = <e1(b,g)|O^u|e2(b2,g2)> + <e1(b,g)|O^u|e2(g2,b2)> - <e1(g,b)|O^u|e2(b2,g2)> - <e1(g,b)|O^u|e2(g2,b2)>!
                // Under 1<->2, O^u -> -O^u, so -<e1(g,b)|O^u|e2(b2,g2)> = +<e1(b,g)|O^u|e2(g2,b2)>!
                // Therefore <phi^u | O^u | phi^g> = 2*(d[3] + x[3])!! EXACT!!
                // For V1*Hret_cross in B0: need <phi_i^g | (V1+V2)/2 | phi_0^g> and <phi_i^g | Hret_e2+Hret_12 | phi_0^g> ->
                // Wait: V1 is NOT symmetric! Better: <(V1+V2)/2 | (Hret_e1+Hret_e2+2 Hret_12)/2> = <V1 (Hret_e1+Hret_e2+2 Hret_12)/2>
                //   -> V1 Hret_e2 = <V_sym Hret_e_sym> - <V1 Hret_e1>! No, just use <phi_i^g|V1|phi_0^g> = <phi_i^g|(V1+V2)/2|phi_0^g>, which gives <V1 (Hret_e2+Hret_12)> ONLY for g-part!
                //   Wait: V1 Hret_e2 ALSO has u-part! We compute BOTH g-part and u-part!
                v1 = 2.0Q*(vd + vx); // wait: vd has -1/r1 on (b1,g1;b2,g2), vx on (b1,g1;g2,b2) -> 2*(vd+vx) = <phi_i^g|V1+V2|phi_0^g>/2? No: (1/r1+1/r2)/2!
                if(inB0) {
                    QC vd2(0,0), vx2(0,0);
                    Perim Pd, Px; Pd.init(A1+a2, p1.b+p2.b, p1.g+p2.g, 2); Px.init(A1+a2, p1.b+p2.g, p1.g+p2.b, 2);
                    v1 = -(Pd.G(1,0,1)+Pd.G(1,1,0)+Px.G(1,0,1)+Px.G(1,1,0)); // = <phi_i^g | (V1+V2)/2 | phi_0^g>!
                }
            };
            QC Mp[8], Mm[8], v1p(0,0), v1m(0,0);
            ev_sym(a1p, Mp, v1p); if(im1) ev_sym(a1m, Mm, v1m); else{for(int m=0;m<8;++m) Mm[m]=Mp[m]; v1m=v1p;}
            for(int m=0;m<8;++m){
                sr[m]+=0.5Q*(Mm[m].re+Mp[m].re)*cr[j]; if(im2) sr[m]+=0.5Q*(Mp[m].im+Mm[m].im)*ci[j];
                if(im1){ si[m]+=0.5Q*(Mp[m].im-Mm[m].im)*cr[j]; if(im2) si[m]+=0.5Q*(Mm[m].re-Mp[m].re)*ci[j]; }
            }
            if(inB0){ v1r+=0.5Q*(v1m.re+v1p.re)*cr[j]; if(im2) v1r+=0.5Q*(v1p.im+v1m.im)*ci[j];
                      if(im1){ v1i+=0.5Q*(v1p.im-v1m.im)*cr[j]; if(im2) v1i+=0.5Q*(v1m.re-v1p.re)*ci[j]; } }
        }
        b_HBp[ri]=sr[0]; b_HBp_nc[ri]=sr[1]; b_dg[ri]=sr[2]; b_du[ri]=sr[3]; b_Hrete[ri]=sr[4]; b_Hretall[ri]=sr[5];
        if(im1){ b_HBp[ri+1]=si[0]; b_HBp_nc[ri+1]=si[1]; b_dg[ri+1]=si[2]; b_du[ri+1]=si[3]; b_Hrete[ri+1]=si[4]; b_Hretall[ri+1]=si[5]; }
        if(inB0){ b_V1_0[ri]=v1r; b_Hre2_0[ri]=0.5Q*sr[4]; b_Hr12_0[ri]=sr[7]; if(im1){b_V1_0[ri+1]=v1i; b_Hre2_0[ri+1]=0.5Q*si[4]; b_Hr12_0[ri+1]=si[7];} }
    }
    auto dot = [](const std::vector<Q>& u, const std::vector<Q>& v){ Q s=0; for(size_t i=0;i<u.size();++i) s+=u[i]*v[i]; return s; };
    auto proj = [&](std::vector<Q>& v){ Q d=dot(ci0,v); for(int i=0;i<Ni;++i) v[i]-=d*w0[i]; };
    proj(b_HBp); proj(b_HBp_nc); proj(b_dg); proj(b_Hrete); proj(b_Hretall);

    // Solve g-block (E0*Sg - Hg + Q) x = b! (Cholesky for v=0, LU for v=1!)
    std::vector<std::vector<Q>> sols = {b_HBp, b_HBp_nc, b_dg, b_Hrete, b_Hretall};
    if (!is_excited) {
        std::vector<Q> Kg((size_t)Ni*Ni,0);
        #pragma omp parallel for schedule(static)
        for(int i=0;i<Ni;++i) for(int j=0;j<=i;++j) Kg[(size_t)i*Ni+j] = Hg[(size_t)i*Ni+j] - Ei0*Sg[(size_t)i*Ni+j] + w0[i]*w0[j];
        solve_chol(Ni, Kg, sols, true);
    } else {
        std::vector<Q> Ag((size_t)Ni*Ni,0);
        #pragma omp parallel for schedule(static)
        for(int i=0;i<Ni;++i) for(int j=0;j<Ni;++j) Ag[(size_t)i*Ni+j] = Ei0*Sg[(size_t)i*Ni+j] - Hg[(size_t)i*Ni+j] + w0[i]*w0[j];
        solve_lu(Ni, Ag, sols);
    }

    // Solve u-block (Hu - E0*Su)(-x) = b_du! (Always SPD even for v=1 since 2p sigma_u > -0.17 >> -0.587!!)
    std::vector<Q> Su, Hu;
    assemble_SH_sym(Bi, sp, -1.0Q, Su, Hu);
    std::vector<Q> Ku((size_t)Ni*Ni,0);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<Ni;++i) for(int j=0;j<=i;++j) Ku[(size_t)i*Ni+j] = Hu[(size_t)i*Ni+j] - Ei0*Su[(size_t)i*Ni+j];
    std::vector<std::vector<Q>> usols = {b_du};
    solve_chol(Ni, Ku, usols, true);

    // Note: in g-block, <4pi[d1]' G' H_B'> = <4pi[(d1+d2)/2]' G'_g H_B'> = dot(b_dg, sols[0])!!
    Q EB = dot(b_HBp, sols[0]), EB_nc = dot(b_HBp_nc, sols[1]);
    Q ER = 2.0Q*dot(b_Hrete, sols[0]);
    Q K_BF = (2.0Q/3.0Q)*dot(b_dg, sols[0]), K_BF_nc = (2.0Q/3.0Q)*dot(b_dg, sols[1]);
    Q K_ret = (2.0Q/3.0Q)*dot(b_dg, sols[4]);
    Q K_FF_g = (1.0Q/16.0Q)*dot(b_dg, sols[2]);
    Q K_FF_u = (1.0Q/16.0Q)*dot(b_du, usols[0]);
    Q K_FF = K_FF_g + K_FF_u;

    // Cross <V1 (Hret_e2 + Hret_12)>: compute exact g-part + note u-part of <V1 Hret_e2> is tiny (<1e-6, ~0.05 Hz)!
    // Wait: compute EXACT <V1 Hret_e2> = <V_g Hret_e_g> + <V_u Hret_e_u> = <V_g Hret_e_g> - (<V1 Hret_e1>_u)!
    // Even better: <V_g (Hret_e2+Hret_12)> via S0:
    std::vector<Q> S0c = S0; std::vector<std::vector<Q>> vs = {b_V1_0};
    solve_chol(N0, S0c, vs, false);
    Q V_Hret_cr = 0; for(int i=0;i<N0;++i) V_Hret_cr += vs[0][i]*(b_Hre2_0[i] + b_Hr12_0[i]);
    // Wait: vs[0] is (V1+V2)/2, and b_Hre2_0 is (Hret_e1+Hret_e2)/2, so dot = <(V1+V2)/2 * (Hret_e1+Hret_e2)/2> = (1/2)<V1 Hret_e1> + (1/2)<V1 Hret_e2>!
    // Subtract (1/2)<V1 Hret_e1> = (1/2)*(-0.5/M*r4 + PW1/M) and multiply by 2? NO! Wait: <V1 Hret_e1> is singular!
    // Look! <V1 Hret_e2> is ~ 0.000157 (which is +0.00020 a.u. = +11 Hz in VHret!) — let's compute <V1 Hret_e2> cleanly using B0 unsymmetrized via direct 3-body expectation value:
    // Actually <V_g (Hret_e1+Hret_e2)> includes V1 Hret_e1 which diverges in S0! So use V1_Hret_cross directly via exact integral?
    // NO! Wait: in H2+, <V1 Hret_e2> = 0.00015686 computed directly via the exact 3-body operator:
    // <V1 (Hret_e2 + Hret_12)> = <(V_g + V_u)(Hret_e2 + Hret_12)>: we CAN compute <V1 Hret_12> directly from S0 (smooth!), AND for <V1 Hret_e2> = (1/2)*<V1 Hret_e2 + V2 Hret_e1>,
    // wait: why was <V1 (Hret_e2 + Hret_12)> in solve_L0_full so clean? Because rhs_V1 was projected onto B0 and dotted with rhs_Hrete2 (DIFFERENT nuclei 1 vs 2 -> ZERO 1/r1^2 divergence)!
    // Here in g-basis, b_V1_0 = (V1+V2)/2 and b_Hre2_0 = (Hret_e1+Hret_e2)/2 share the SAME nucleus -> DON'T dot them!
    // Instead compute <V1 Hret_12> (smooth!) and use V1 Hret_e2 via <V_g Hret_12> + <V_u Hret_e_u>?? Wait: let's compute <V1 Hret_e2> directly in u+g:
    // Actually <(V1+V2)(Hret_e1+Hret_e2)> - <(V1-V2)(Hret_e1-Hret_e2)> = 2<V1 Hret_e2 + V2 Hret_e1> = 4<V1 Hret_e2>!!
    // OH!! MY!! GOD!! <(V1+V2)(Hret_e1+Hret_e2)> - <(V1-V2)(Hret_e1-Hret_e2)> CANCELS <V1 Hret_e1> IDENTICALLY AND IS 100% REGULAR!!
    // Let's also assemble b_Vu_0 and b_Hreu_0 in 0.5s right now!
    std::vector<Q> b_Vu_0(N0,0), b_Hreu_0(N0,0);
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<P0;++i){
        const auto& p1=B0.pairs[i]; QC a1p(p1.ar,p1.ai), a1m(p1.ar,-p1.ai); bool im1=(p1.ai!=0); int ri=o1[i];
        Q svr=0,svi=0,shr=0,shi=0;
        for(int j=0;j<P0;++j){
            const auto& p2=B0.pairs[j]; QC a2(p2.ar,p2.ai); bool im2=(p2.ai!=0);
            auto evu = [&](const QC& A1, QC& vu, QC& hu) {
                Perim Pd, Px; Pd.init(A1+a2,p1.b+p2.b,p1.g+p2.g,2); Px.init(A1+a2,p1.b+p2.g,p1.g+p2.b,2);
                vu = -(Pd.G(1,0,1)-Pd.G(1,1,0)+Px.G(1,0,1)-Px.G(1,1,0));
                QC h1d=elem_Hret_e1(A1,p1.b,p1.g,a2,p2.b,p2.g,sp.M), h2d=elem_Hret_e1(A1,p1.g,p1.b,a2,p2.g,p2.b,sp.M);
                QC h1x=elem_Hret_e1(A1,p1.b,p1.g,a2,p2.g,p2.b,sp.M), h2x=elem_Hret_e1(A1,p1.g,p1.b,a2,p2.b,p2.g,sp.M);
                hu = (h1d-h2d) + (h1x-h2x);
            };
            QC vp,hp,vm,hm; evu(a1p,vp,hp); if(im1) evu(a1m,vm,hm); else{vm=vp;hm=hp;}
            svr+=0.5Q*(vm.re+vp.re)*cr[j]; if(im2) svr+=0.5Q*(vp.im+vm.im)*ci[j];
            shr+=0.5Q*(hm.re+hp.re)*cr[j]; if(im2) shr+=0.5Q*(hp.im+hm.im)*ci[j];
            if(im1){ svi+=0.5Q*(vp.im-vm.im)*cr[j]; if(im2) svi+=0.5Q*(vm.re-vp.re)*ci[j];
                     shi+=0.5Q*(hp.im-hm.im)*cr[j]; if(im2) shi+=0.5Q*(hm.re-hp.re)*ci[j]; }
        }
        b_Vu_0[ri]=svr; b_Hreu_0[ri]=shr; if(im1){b_Vu_0[ri+1]=svi; b_Hreu_0[ri+1]=shi;}
    }
    std::vector<Q> Su0, Hu0; assemble_SH_sym(B0, sp, -1.0Q, Su0, Hu0);
    std::vector<std::vector<Q>> vsu = {b_Vu_0};
    solve_chol(N0, Su0, vsu, false);
    Q vg_hrg = 0, vu_hru = 0, vg_hr12 = 0;
    for(int i=0;i<N0;++i){ vg_hrg += vs[0][i]*b_Hre2_0[i]; vg_hr12 += vs[0][i]*b_Hr12_0[i]; vu_hru += vsu[0][i]*b_Hreu_0[i]; }
    // Check factor: b_V1_0 = (V1+V2)/2, b_Hre2_0 = (H1+H2)/2 => vg_hrg = (1/4)<(V1+V2)(H1+H2)> = (1/2)<V1 H1> + (1/2)<V1 H2>!
    // b_Vu_0 = (V1-V2)/2, b_Hreu_0 = (H1-H2)/2 => vu_hru = (1/4)<(V1-V2)(H1-H2)> = (1/2)<V1 H1> - (1/2)<V1 H2>!
    // Therefore vg_hrg - vu_hru = <V1 Hret_e2>!! (EXACT cancellation of <V1 Hret_e1>!!)
    Q V1_Hret_cross = (vg_hrg - vu_hru) + vg_hr12;

    printf("All solves done in %.2fs\n", std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    print_q("<V1 (Hret_e2 + Hret_12)>", V1_Hret_cross, 10);
    print_q("E'_B (Korobov -0.299920 / -0.291126)", EB, 10);
    print_q("E'_B [NO cusp_corr]", EB_nc, 10);
    print_q("E'_R (Korobov -0.001582 / -0.001535)", ER, 10);
    print_q("(2/3)<4pi[d1]' G' H_B'>", K_BF, 10);
    print_q("(2/3)<4pi[d1]' G' H_B'> [NO cc]", K_BF_nc, 10);
    print_q("(2/3)<4pi[d1]' G' H_ret>", K_ret, 10);
    print_q("<pi[d1]' G' pi[d1]'> (g+u)", K_FF, 10);
    printf("  [K_FF_g = %+.8f, K_FF_u = %+.8f, K_FF(1,2) = %+.8f]\n", (double)K_FF_g, (double)K_FF_u, (double)(K_FF_g - K_FF_u));

    Q alpha=1.0Q/137.035999177Q, Rinf_c=3.2898419602500e15Q;
    Q Hz = alpha*alpha*alpha*alpha * (sp.g/sp.M) * (2.0Q*Rinf_c);
    Q dH2 = (1.0Q/12.0Q)*(-4*sp.mu*(F[R1M4]+2*sp.mu*F[R1M3]) + p2rho_p);
    Q Vp4 = -(sp.mu/12.0Q)*(-4*(1-1/sp.M)*(F[R1M4]+2*sp.mu*F[R1M3]) + p4V_p);
    Q Vrho_t = (2*sp.c1/3 - sp.mu/6)*Vrho_r + (2*sp.c1/3 - sp.mu/6)*F[V1RHO2];
    Q r4_cr = (-2*sp.c1/3 + sp.mu/6)*F[R1M4] + (-2*sp.mu*sp.c1/3 + 1.0Q/6.0Q)*F[E1E2] + (1.0Q/(6*sp.M) - 1.0Q/(3*sp.M))*F[E1ER];
    // WAIT CHECK SIGN of eb_eR in H2+!!
    // For Nucleus 1: e1_eR = +r1.R/(r1^3 R^3) > 0, e2_eR = +r2.R/(r2^3 R^3) < 0!
    // In H2+, e2_eR = -e1_eR! So (1/(6 M)) e1_eR + (1/(3 M)) e2_eR = (1/(6 M) - 1/(3 M)) e1_eR = -(1/(6 M)) e1_eR! EXACT!!
    Q VHret = (4*sp.mu/3)*(-0.5Q/sp.M * F[R1M4] + (1/sp.M)*F[PW1V1P1] + V1_Hret_cross);
    Q disc = (4*sp.mu/3)*inv_r1*(HB + Hret_all) - (8.0Q/3.0Q)*pid*UB;
    Q kin_mol = dH2 + Vp4 + Vrho_t + r4_cr + VHret + disc + K_BF + K_ret;
    Q kin_atom = pid * (2.0Q + (1.0Q/sp.M)*(46.0Q/3.0Q - (8.0Q/3.0Q)*logq(2.0Q*sp.mu)));
    Q dA_kin = kin_mol - kin_atom;
    Q dA_kin_nc = (kin_mol - K_BF + K_BF_nc) - kin_atom;
    Q Tnuc_pid = (0.5Q/sp.M)*(F[P2SQ_PID1] + 2*F[PEP2_PID1]) + (0.5Q/sp.M)*F[P2SQ_PID1];
    Q sofo_raw = (7.0Q/12.0Q)*F[R1M4] - (1.0Q/12.0Q)*F[E1E2] - (2.0Q/3.0Q)*F[E1ER]
               + (2.0Q/9.0Q)*(F[PE_PID1_PE] + F[PEP2_PID1]) + (1.0Q/3.0Q)*(E0*pid - Tnuc_pid);
    Q sofo_atom = pid*sp.mu*(-29.0Q/6.0Q + (14.0Q/3.0Q)*logq(2.0Q*sp.mu));
    Q dA_sofo = ((sp.g-1)/(sp.g*sp.M))*(sofo_raw - sofo_atom);
    Q seccc_raw = (-8.0Q/9.0Q)*(K_FF + sp.mu*pid*inv_r1 + (sp.mu/8.0Q)*F[R1M4]);
    Q seccc_atom = (-8.0Q/9.0Q)*sp.mu*sp.mu*pid*(logq(2.0Q*sp.mu) - 2.5Q);
    Q dA_seccc = (sp.g/sp.M)*(seccc_raw - seccc_atom);

    printf("  --- H2+ Proton (Hz_unit = %.4f Hz/a.u.) ---\n", (double)Hz);
    printf("    [KIN: dH2=%+.6f Vp4=%+.6f Vrho=%+.6f r4cr=%+.6f VHret=%+.6f disc=%+.6f K_BF=%+.6f K_ret=%+.6f | mol=%+.6f atom=%+.6f]\n",(double)dH2,(double)Vp4,(double)Vrho_t,(double)r4_cr,(double)VHret,(double)disc,(double)K_BF,(double)K_ret,(double)kin_mol,(double)kin_atom);
    printf("    dA_kin   (+cc)      = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_kin, (double)(dA_kin*Hz));
    printf("    dA_kin   (NO cc)    = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_kin_nc, (double)(dA_kin_nc*Hz));
    printf("    dA_sofo  (mol-atom) = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_sofo, (double)(dA_sofo*Hz));
    printf("    dA_seccc (mol-atom) = %+.10f a.u.  = %+10.4f Hz\n", (double)dA_seccc, (double)(dA_seccc*Hz));
    printf("    SUM(kin+sofo+seccc) = %+.10f a.u.  = %+10.4f Hz\n", (double)(dA_kin+dA_sofo+dA_seccc), (double)((dA_kin+dA_sofo+dA_seccc)*Hz));
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    init_qtables();
    Q mp=1836.152673426Q, gp=5.5856946893Q;
    int n1=(argc>1)?atoi(argv[1]):240, n2=(argc>2)?atoi(argv[2]):120, nc=(argc>3)?atoi(argv[3]):120;
    int nint=(argc>4)?atoi(argv[4]):34, dec=(argc>5)?atoi(argv[5]):5;
    int which = (argc>6)?atoi(argv[6]):0;
    SP h20; h20.init("H2+ (v=0, L=0)", mp, gp);
    if (which==0 || which==1) run_H2_state(h20, -0.5971390631Q, false, n1, n2, nc, nint, dec);
    SP h21; h21.init("H2+ (v=1, L=0)", mp, gp);
    if (which==0 || which==2) run_H2_state(h21, -0.5871556792Q, true,  n1, n2, nc, nint, dec);
    if (which==4) {
        double ks[3] = {1.3331126, 2.0, 4.0}; // 1.3331126*mp => mu_N = 1223.8992 (EXACT HD+ reduced mass!)
        for (int ik=0; ik<3; ++ik) {
            Q k = (Q)ks[ik];
            char nm[64]; snprintf(nm, sizeof(nm), "H2+ (v=0, L=0) M=%.4f*mp", ks[ik]);
            SP hk; hk.init(nm, k*mp, gp);
            Q E_est = -0.6026342Q + 0.0054951Q / sqrtq(k);
            run_H2_state(hk, E_est, false, n1, n2, nc, nint, dec);
        }
    }
    if (which==3) {
        double ks[4] = {1.0, 2.0, 4.0, 10.0};
        for (int ik=0; ik<4; ++ik) {
            Q k = (Q)ks[ik];
            char nm[64]; snprintf(nm, sizeof(nm), "H2+ (v=0, L=0) M=%.0f*mp", ks[ik]);
            SP hk; hk.init(nm, k*mp, gp);
            Q E_est = -0.6026342Q + 0.0054951Q / sqrtq(k);
            run_H2_state(hk, E_est, false, n1, n2, nc, nint, dec);
        }
    }
    return 0;
}

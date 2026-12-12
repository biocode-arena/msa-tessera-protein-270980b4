#pragma once

// Per-residue turn tendencies are also used to vary gap-open costs.
constexpr float turn[21] = {-.6,-.1,.98,.85,0,-.1,-.3,1.3,-.1,-.85,-.83,0,-.7,-.7,1.34,.56,0,-.1,.25,-.85,0};
struct Model{
  float odds[AA+1][AA+1];
  Model() {
    for (int a = 0; a<=AA; a++) for (int b = 0; b<=AA; b++) {
      double s = 0;
      if (a<AA&&b<AA) {
        int i = max(a,b),j = min(a,b);
        s = (.75*medium[i][j]+.25*gon[i][j])*.02302585093+.1*turn[a]*turn[b];
      }
      odds[a][b] = exp(s-.015);
    }
  }
};
const Model& parameters() {static Model m; return m;}
#include "profile.h"

struct Hit {int col; float p;};
struct Sparse {
  vector<int> off;
  vector<Hit> hits;
  int rows() const{return int(off.size())-1;}
  Sparse transpose(int n) const{
    Sparse out;
    out.off.assign(n+1,0);
    for (auto& h:hits) out.off[h.col+1]++;
    partial_sum(out.off.begin(),out.off.end(),out.off.begin());
    auto pos = out.off;
    out.hits.resize(hits.size());
    for (int i = 0; i<rows(); i++) for (int k = off[i]; k<off[i+1]; k++) {
      auto h = hits[k]; out.hits[pos[h.col]++] = {i,h.p};
    }
    return out;
  }
  float strength(int m) const{
    double total = 0;
    for (auto h:hits) total+=h.p*h.p;
    return sqrt(total/max(1,min(rows(),m)));
  }
};
using Library = vector<vector<Sparse>>;

// Cells on an anti-diagonal have no dependencies on one another. Read
// match factors in this layout and reuse their storage for the posteriors.
void fill_odds(const Track& x,const Track& y,float* prob) {
  int n = x.len(),m = y.len();
  const auto& mod = parameters();
  bool profile = x.members>1||y.members>1;
  float gain = .25f*(x.diversity+y.diversity);
  for (int d = 0; d<n+m-1; d++) {
    int lo = max(0,d-n+1),hi = min(d,m-1);
    if (profile) {
      for (int j = lo; j<=hi; j++) {
        int i = d-j;
        float s = inner(x.feature[i],y.feature[j]);
        prob[j-lo] = s*(1+gain*(s-1)/(1+.35f*s))*(.75f+.25f*x.occ[i]*y.occ[j]);
      }
    } else {
      #pragma omp simd
      for (int j = lo; j<=hi; j++) {
        int i = d-j;
        float s = .1f*(x.helix[i]*y.helix[j]+x.strand[i]*y.strand[j]);
        prob[j-lo] = mod.odds[x.letters[i]][y.letters[j]]*(1+s+.5f*s*s);
      }
    }
    prob+=hi-lo+1;
  }
}

// For cell (i,j), take the path mass from the previous diagonal match
// position, multiply by the substitution odds, and start or extend the
// horizontal and vertical gap states. Scale all live states together.
// The reverse sweep obtains match marginals by including the match
// factor exactly once and dividing by the full partition sum.
template<bool backward>
void wave(const Track& left,const Track& right,float* prob,float* forward,
                    vector<int>& scales,double& total,int& finalscale) {
  int n = left.len(),m = right.len(),last = n+m-2;
  vector<float> store((size_t)(m+2)*8);
  float *prev = store.data(),*h = prev+m+2,*u = h+m+2,*v = u+m+2;
  float *l = v+m+2,*r = l+m+2,*l2 = r+m+2,*r2 = l2+m+2;
  vector<float> ga(n),gb(m),term(max(n,m));
  for (int i = 0; i<n; i++) ga[i] = left.gap[backward?i:n-i];
  for (int j = 0; j<m; j++) gb[j] = right.gap[backward?m-1-j:j+1];
  const float go = expf(-5.f),ge = expf(-.24f);
  // Flatten the long-gap cost as the difference in lengths grows.
  float stretch = 1+max(0,abs(n-m)-80)*.004f+max(0,min(n,m)-500)*.002f;
  float g2 = expf(-8.6f)/stretch,e2 = expf(-.08f/stretch);
  float endext = expf(-.015f/stretch);
  term[0] = 1;
  for (int i = 1; i<max(n,m); i++) term[i] = i>1?term[i-1]*endext:expf(-2.5f);
  int level = 0;
  float boundary = 1;
  size_t offset = backward?(size_t) n*m:0;
  vector<float> matches(m);
  for (int d = 0; d<=last; d++) {
    int lo = max(0,d-n+1),hi = min(d,m-1),count = hi-lo+1;
    if (backward) offset-=count;
    float norm = 1;
    if (backward) {
      int z = level+scales[last-d]-finalscale;
      double scale = z==0?1.0:z==-1?1.e-8:z==1?1.e8:pow(1.e8,clamp(z,-30,30));
      norm = (float) min(1e30,scale/total);
    } else scales[d] = level;
    if (!lo) h[0] = term[d]*boundary;
    if (hi==d) h[hi] = term[d]*boundary;
    float *out = forward+offset,*cell = prob+offset;
    #pragma omp simd
    for (int j = lo; j<=hi; j++) {
      matches[j] = h[j]*cell[backward?hi-j:j-lo];
      if (!backward) out[j-lo] = h[j];
    }
    #pragma omp simd
    for (int j = lo; j<=hi; j++) {
      float score = matches[j],up = u[j+1],up2 = v[j+1];
      float bx = score*ga[n-1-d+j],by = score*gb[j];
      h[j+1] = score+up+up2+l[j]+r[j];
      l2[j+1] = l[j]*ge+bx*go;
      r2[j+1] = r[j]*e2+bx*g2;
      u[j+1] = up*ge+by*go;
      v[j+1] = up2*e2+by*g2;
      if (backward) cell[hi-j] = min(1.f,norm*score*out[hi-j]);
    }
    if (!backward) {
      if (d>=n-1) total+=matches[lo]*term[m-1-lo];
      if (d>=m-1&&d!=last) total+=matches[hi]*term[last-d];
      offset+=count;
    }
    swap(h,prev); swap(l,l2); swap(r,r2);
    if ((d&7)==7) {
      float peak = 0;
      #pragma omp simd reduction(max:peak)
      for (int j = lo; j<=hi; j++) peak = max(peak,prev[j+1]);
      if (peak>1.e8f||(peak>0 && peak<1.e-12f && level>=-2)) {
        float factor = peak>1.e8f?1.e-8f:1.e8f;
        level+=peak>1.e8f?1:-1;
        boundary*=factor;
        if (!backward) total*=factor;
        for (int j = lo; j<=hi; j++) {
          prev[j+1]*=factor; h[j+1]*=factor; l[j+1]*=factor;
          r[j+1]*=factor; u[j+1]*=factor; v[j+1]*=factor;
        }
      }
    }
  }
  if (!backward) {total = max(1.e-25,total); finalscale = level;}
}

float* workspace(size_t cells) {
  thread_local vector<float> data;
  if (data.size()<cells) data.resize(cells);
  return data.data();
}

Sparse compute_pair(const Track& x,const Track& y,float cutoff) {
  int n = x.len(),m = y.len();
  Sparse out;
  out.off.assign(n+1,0);
  if (!n||!m) return out;
  vector<int> scales(n+m);
  // Reuse the two dense buffers for successive comparisons on this worker.
  size_t cells = (size_t) n*m;
  float *prob = workspace(2*cells),*prefix = prob+cells;
  fill_odds(x,y,prob);
  double total = 0; int finalscale = 0;
  wave<false>(x,y,prob,prefix,scales,total,finalscale);
  wave<true>(x,y,prob,prefix,scales,total,finalscale);

  // Scanning diagonals in ascending order produces sorted column indices
  // inside each row without sorting the entire match list.
  struct Entry{int i,j; float value;};
  vector<Entry> hits;
  hits.reserve(3*n);
  for (int d = 0; d<n+m-1; d++) {
    int lo = max(0,d-n+1),hi = min(d,m-1);
    for (int j = lo; j<=hi; j++) {
      float v = prob[j-lo];
      if (v>=cutoff) {
        hits.push_back({d-j,j,v});
        out.off[d-j+1]++;
      }
    }
    prob+=hi-lo+1;
  }
  partial_sum(out.off.begin(),out.off.end(),out.off.begin());
  out.hits.resize(hits.size());
  auto pos = out.off;
  for (auto& h:hits) out.hits[pos[h.i]++] = {h.j,h.value};
  return out;
}

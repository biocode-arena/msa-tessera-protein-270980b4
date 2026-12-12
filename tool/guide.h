#pragma once

// Maintain a nearest neighbour per live cluster. Only rows whose chosen
// neighbour was touched can acquire a higher minimum during a merge.
struct Tree {
  vector<array<int,2>> child;
  vector<int> size;
  vector<float> height;
  explicit Tree(Dist d,float single = .25f) {
    int n = d.size();
    child.resize(2*n-1,{-1,-1}); size.assign(2*n-1,1); height.resize(2*n-1);
    vector<int> active(n),id(n),nn(n,-1);
    iota(active.begin(),active.end(),0); id = active;
    auto update = [&](int i) {
      float best = 1e20f;
      nn[i] = -1;
      for (int j:active) if (i!=j && d[i][j]<best) {
        best = d[i][j]; nn[i] = j;
      }
    };
    for (int i:active) update(i);
    for (int k = n; k<2*n-1; k++) {
      int x = active.front();
      for (int i:active) if (d[i][nn[i]]<d[x][nn[x]]) x = i;
      int y = nn[x];
      auto& p = child[k]; p = {id[x],id[y]};
      size[k] = size[p[0]]+size[p[1]];
      height[k] = d[x][y]; id[x] = k;
      active.erase(find(active.begin(),active.end(),y));
      float w = float(size[p[0]])/size[k];
      for (int z:active) if (z!=x) {
        float a = d[x][z],b = d[y][z];
        d[z][x] = d[x][z] = (1-single)*(a*w+b*(1-w))+single*min(a,b);
      }
      for (int i:active) if (i==x||nn[i]==x||nn[i]==y) update(i);
    }
  }
};

struct Words {
  static constexpr int T = 125; // 8000 bits
  uint64_t exact[T] = {},reduced[64] = {};
  float nx = 0,nr = 0;
  explicit Words(const string& seq) {
    // Compact triples in the full alphabet and quadruples in eight classes.
    const int red[] = {0,1,2,2,3,2,2,4,5,6,6,1,6,7,5,0,0,7,7,6,0};
    unsigned u = 0,v = 0; int l = 0;
    for (char c:seq) {
      int a = min(code(c),19); u = (u*20+a)%8000; v = (v*8+red[a])%4096;
      if (++l>=3) exact[u/64] |= uint64_t(1)<<(u%64);
      if (l>=4) reduced[v/64] |= uint64_t(1)<<(v%64);
    }
    for (auto w:exact) nx+=__builtin_popcountll(w);
    for (auto w:reduced) nr+=__builtin_popcountll(w);
  }
  float distance(const Words& b) const{
    int a1 = 0,a2 = 0;
    for (int i = 0; i<T; i++) a1+=__builtin_popcountll(exact[i]&b.exact[i]);
    for (int i = 0; i<64; i++) a2+=__builtin_popcountll(reduced[i]&b.reduced[i]);
    auto adjusted = [](float v,float a,float b,float bins) {
      float overlap = a*b/(bins+.65f*(a+b));
      return (v-overlap)/max(1.f, .65f*min(a,b)+.35f*sqrtf(a*b)-overlap);
    };
    return 1-.68f*adjusted(a1,nx,b.nx,4600)-.32f*adjusted(a2,nr,b.nr,1320);
  }
};

Dist words() {
  vector<Words> sketches; sketches.reserve(N);
  for (auto& s:seq) sketches.emplace_back(s);
  Dist d(N,vector<float>(N));
  #pragma omp parallel for schedule(dynamic,4)
  for (int i = 0; i<N; i++) for (int j = 0; j<i; j++)
    d[i][j] = d[j][i] = sketches[i].distance(sketches[j]);
  return d;
}

// For longer comparison ranges, a bit set encodes the positions where
// the LCS length increases as one advances along a row of the DP.
struct Masks{
  vector<uint64_t> mask;
  vector<unsigned char> codes;
  int width;
  explicit Masks(const string& s):width((s.size()+63)/64) {
    mask.assign((AA+1)*width,0);
    for (int k = 0; k<(int) s.size(); k++) {
      int c = code(s[k]); codes.push_back(c);
      mask[c*width+k/64] |= 1ULL<<(k%64);
    }
  }
  int length(const Masks& b,vector<uint64_t>& row) const{
    row.assign(width,0);
    for (int c:b.codes) {
      const auto* a = mask.data()+c*width;
      uint64_t shift = 1,borrow = 0;
      for (int u = 0; u<width; u++) {
        uint64_t x = row[u],next = (x<<1)|shift;
        shift = x>>63;
        uint64_t lhs = x|a[u],diff = lhs-next-borrow;
        borrow = (next>lhs)|(borrow&(next==lhs));
        row[u] = lhs&~diff;
      }
    }
    int len = 0;
    for (auto w:row) len+=__builtin_popcountll(w);
    return len;
  }
};

Dist affinities() {
  Dist d = words();
  long long residues = 0;
  for (auto& s:seq) residues+=s.size();
  float amount = residues<125000 ? (N<=180?.9f:.65f) : 0.f;
  if (amount>0) {
    vector<Masks> mask;
    for (auto& s:seq) mask.emplace_back(s);
    #pragma omp parallel
    {
      vector<uint64_t> work;
      #pragma omp for schedule(dynamic)
      for (int i = 0; i<N; i++) for (int j = 0; j<i; j++) {
        float mn = min(seq[i].size(),seq[j].size()),mx = max(seq[i].size(),seq[j].size());
        if (!mn) continue;
        float ident = mask[i].length(mask[j],work)/sqrt(mn*mx);
        float high = clamp((ident-.24f)/.76f,0.f,1.f);
        d[i][j] = d[j][i] = 1-(1-d[i][j])*(1-amount)-amount*high*high;
      }
    }
  }
  return d;
}

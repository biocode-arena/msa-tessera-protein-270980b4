#pragma once

// Fast log near one. Reduce to a mantissa in [0.75,1.5) and use a
// truncated expansion in (m-1)/(m+1).
inline float log_odds(float x) {
  int bits;
  memcpy(&bits,&x,4);
  int e = (bits-0x3f400000)>>23;
  bits-=e*0x800000;
  float m;
  memcpy(&m,&bits,4);
  float t = (m-1)/(m+1);
  return e*.69314718f+t*(2+.66666667f*t*t);
}

// Align two uncompressed profiles. Terminal gaps use their own affine cost.
string join_path(const Group& a,const Group& b,float similarity) {
  int n = a.len(),m = b.len();
  if (!n||!m) return string(n,'A')+string(m,'B');
  Track x(a,0),y(b,0);
  const float neg = -1.e20f;
  float shift = .12f,ext = .22f,cost = 4.8f;
  float end = 1.2f,tail = .024f;
  float gain = 1+.32f*(x.diversity+y.diversity);
  auto opening = [&](const Track& t) {
    vector<float> o(t.len()+1);
    for (int k = 1; k<t.len(); k++) {
      float oc = min(t.occ[k],t.occ[k-1]);
      o[k] = max(.2f,(cost-.55f*logf(t.gap[k]))*(.18f+.82f*oc));
    }
    o.front() = o.back() = end;
    return o;
  };
  auto ox = opening(x),oy = opening(y);
  vector<float> h(m+1),up(m+1,neg),score(m+17);
  int band = similarity>.07f?abs(m-n)+30+int(.035f*m):m;
  band = max(1,min({m,band,10000000/max(n,1)}));
  int stride = min(m,2*band+1);
  vector<unsigned char> trace((size_t) stride*n);
  vector<int> begin(n+1);
  for (int j = 1; j<=m; j++) h[j] = -end-tail*j;
  int last = m;
  bool simple = (a.size()==1&&b.size()==1);
  // Transpose the right profile in small tiles to evaluate sixteen
  // independent dot products at once with contiguous reads.
  using Tile = array<array<float,16>,AA>;
  vector<Tile> tiles;
  if (!simple) {
    tiles.resize((m+15)/16);
    for (int j = 0; j<m; j++) for (int k = 0; k<AA; k++)
      tiles[j/16][k][j%16] = y.feature[j][k];
  }
  static const auto table = []() {
    array<array<float,AA+1>,AA+1> t;
    for (int i = 0; i<=AA; i++) for (int j = 0; j<=AA; j++) t[i][j] = log(parameters().odds[i][j]);
    return t;
  }();
  for (int i = 1; i<=n; i++) {
    int mid = int((long long) i*m/n),lo = begin[i] = max(1,mid-band),hi = min(m,mid+band);
    float diag = lo-1<=last?h[lo-1]:neg,left = neg,prev = lo==1?-end-tail*i:neg;
    h[lo-1] = prev;
    if (simple) {
      const auto& s = table[x.letters[i-1]];
      for (int j = lo; j<=hi; j++) score[j] = s[y.letters[j-1]]+shift;
    } else {
      for (int t = (lo-1)/16; t<=(hi-1)/16; t++) {
        float sum[16] = {};
        for (int k = 0; k<AA; k++) {
          float w = x.feature[i-1][k];
          #pragma omp simd
          for (int j = 0; j<16; j++) sum[j]+=w*tiles[t][k][j];
        }
        for (int j = 0; j<16; j++) score[t*16+j+1] = sum[j];
      }
      #pragma omp simd
      for (int j = lo; j<=hi; j++)
        score[j] = (gain*log_odds(score[j])+shift)*x.occ[i-1]*y.occ[j-1];
    }
    const float gx = ext*x.occ[i-1];
    for (int j = lo; j<=hi; j++) {
      float match = diag+score[j];
      diag = j<=last?h[j]:neg;
      float op1 = diag-oy[j],op2 = prev-ox[i];
      float u = up[j]-(j==m?tail:gx),v = left-(i==n?tail:ext*y.occ[j-1]);
      up[j] = max(u,op1); left = max(v,op2);
      unsigned char bits = 4*(u>op1)+8*(v>op2);
      bits+=match>=max(left,up[j])?0:(left>up[j]?2:1);
      h[j] = prev = max(match,max(left,up[j]));
      trace[(size_t)(i-1)*stride+j-lo] = bits;
    }
    last = hi;
  }
  string ops;
  int i = n,j = m,state = 0;
  while (i&&j) {
    int k = j-begin[i];
    if (k<0||k>=stride) break;
    int t = trace[(size_t)(i-1)*stride+k]; if (!state) state = t&3;
    if (state==1) {ops+='A'; i--; if (!(t&4)) state = 0;}
    else if (state==2) {ops+='B'; j--; if (!(t&8)) state = 0;}
    else {ops+='M';--i;--j;}
  }
  ops.append(i,'A'); ops.append(j,'B');
  reverse(ops.begin(),ops.end());
  return ops;
}

Group progressive(const Tree& t,int node) {
  if (node<N) return {{node},{seq[node]}};
  auto [l,r] = t.child[node];
  Group a = progressive(t,l),b = progressive(t,r);
  return combine(a,b,join_path(a,b,1-t.height[node]));
}

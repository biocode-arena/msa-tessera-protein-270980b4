#pragma once
struct Evidence {
  Library libs;
  Dist dist;
  int N;
  const vector<Track>& tracks;
  vector<pair<int,int>> pairs;
  vector<float> weight;

  explicit Evidence(const vector<Track>& input):N(input.size()),tracks(input) {
    libs.resize(N,vector<Sparse>(N)); dist.resize(N,vector<float>(N));
    for (int i = 0; i<N; i++) for (int j = 0; j<i; j++) pairs.emplace_back(j,i);

    sort(pairs.begin(),pairs.end(),[&](auto p,auto q) {
      return (long long) tracks[p.first].len()*tracks[p.second].len()>
                    (long long) tracks[q.first].len()*tracks[q.second].len();
    });
    float cutoff = N>32?.015f:.01f;
    #pragma omp parallel for schedule(dynamic) if(N>=4)
    for (int k = 0; k<(int) pairs.size(); k++) {
      auto [i,j] = pairs[k];
      Sparse &s = libs[i][j];
      s = compute_pair(tracks[i],tracks[j],cutoff);
      libs[j][i] = s.transpose(tracks[j].len());
      dist[i][j] = dist[j][i] = 1-s.strength(tracks[j].len());
    }
  }

  void weights() {
    constexpr float alpha = .3f,beta = .25f;
    weight.resize(N);
    for (int i = 0; i<N; i++) {
      float count = 0;
      for (int j = 0; j<N; j++)
        count+=powf(max(0.f,1-dist[i][j]),6.f);
      weight[i] = powf(count,-alpha)*powf(tracks[i].members,beta);
    }
  }
  static Library prune(const Library& from,float limit,int keep) {
    int n = from.size();
    Library sparse(n,vector<Sparse>(n));
    #pragma omp parallel for schedule(dynamic) if(n>=6)
    for (int i = 0; i<n; i++) for (int j = 0; j<n; j++) if (i!=j) {
      auto& s = from[i][j];
      auto& z = sparse[i][j];
      z.off.reserve(s.rows()+1); z.off.push_back(0);
      z.hits.reserve(min((int) s.hits.size(),keep*s.rows()+32));
      for (int r = 0; r<s.rows(); r++) {
        for (int q = s.off[r]; q<s.off[r+1]; q++)
          if (s.hits[q].p>=limit) z.hits.push_back(s.hits[q]);
        if ((int) z.hits.size()-z.off.back()>keep) {
          auto a = z.hits.begin()+z.off.back();
          nth_element(a,a+keep,z.hits.end(),[](auto a,auto b) {return a.p>b.p;});
          z.hits.resize(z.off.back()+keep);
        }
        z.off.push_back(z.hits.size());
      }
    }
    return sparse;
  }
  void relax() {
    // Read from a pruned snapshot. Each thread exclusively owns one
    // unordered output pair and can overwrite both orientations in place.
    auto via = prune(libs,.02f,N>24?5:8);
    float base = 2.f,power = .4f;
    #pragma omp parallel for schedule(dynamic) if(N>=4)
    for (int k = 0; k<(int) pairs.size(); k++) {
      auto [i,j] = pairs[k];
      Sparse& s = libs[i][j];
      int n = tracks[i].len(),m = tracks[j].len();
      if (s.hits.empty()) continue;
      // No need to zero the entire dense scratch matrix. Only cells
      // of the original match mask will be read after the products.
      float* mat = workspace((size_t) n*m);
      for (int r = 0; r<n; r++) for (int p = s.off[r]; p<s.off[r+1]; p++)
        mat[(size_t) r*m+s.hits[p].col] = 0;
      float norm = base;
      vector<pair<float,int>> bridges; bridges.reserve(N);
      for (int z = 0; z<N; z++) if (z!=i&&z!=j) {
        float quality = max(.001f,min(1-dist[i][z],1-dist[z][j]));
        bridges.emplace_back(quality,z);
      }
      if (bridges.size()>18) {
        nth_element(bridges.begin(),bridges.begin()+18,bridges.end(),greater<pair<float,int>>());
        bridges.resize(18);
      }
      for (auto [quality,z]:bridges) {
        const auto &a = via[i][z],&b = via[z][j];
        float w = weight[z]*powf(quality,power);
        norm+=w;
        for (int r = 0; r<n; r++) {
          float* dst = mat+(size_t) r*m;
          for (int p = a.off[r]; p<a.off[r+1]; p++) {
            auto h = a.hits[p]; h.p*=w;
            for (int q = b.off[h.col]; q<b.off[h.col+1]; q++) {
              auto t = b.hits[q]; dst[t.col]+=h.p*t.p;
            }
          }
        }
      }
      auto& reverse = libs[j][i];
      auto pos = reverse.off;
      for (int r = 0; r<n; r++) for (int p = s.off[r]; p<s.off[r+1]; p++) {
        auto &h = s.hits[p];
        h.p = (base*h.p+mat[(size_t) r*m+h.col])/norm;
        reverse.hits[pos[h.col]++].p = h.p;
      }
    }

  }
};

struct Strip{
  int first,last,prior = -1;
  size_t offset = 0;
};

vector<vector<int>> index_rows(const Group& g) {
  vector<vector<int>> pos(g.size());
  for (int k = 0; k<g.size(); k++) {
    pos[k].reserve(g.len());
    for (int i = 0; i<g.len(); i++) if (g.rows[k][i]!='-') pos[k].push_back(i);
  }
  return pos;
}

// Map the sparse match evidence into the two alignments. Store only the
// intervals between the first and last potentially supported column per row.
struct Projection {
  vector<Strip> spans;
  vector<float> data;
  float average = 0;
  Projection(const Group& a,const Group& b,const Evidence& e,
                        const vector<int>& ai,const vector<int>& bi) {
    int n = a.len(),m = b.len();
    auto x = index_rows(a),y = index_rows(b);
    spans.assign(n,Strip{m,0});
    if (!ai.empty()&&!bi.empty()) {
      for (int i = 0,j = 0; i<n&&j<m;) {
        if (ai[i]<bi[j])++i;
        else if (ai[i]>bi[j])++j;
        else {spans[i].prior = j; spans[i].first = j; spans[i].last = j+1;++i;++j;}
      }
    }
    for (int k = 0; k<a.size(); k++) for (int l = 0; l<b.size(); l++) {
      const auto& s = e.libs[a.ids[k]][b.ids[l]];
      for (int r = 0; r<s.rows(); r++) if (s.off[r+1]>s.off[r]) {
        auto& z = spans[x[k][r]];
        z.first = min(z.first,y[l][s.hits[s.off[r]].col]);
        z.last = max(z.last,1+y[l][s.hits[s.off[r+1]-1].col]);
      }
    }
    size_t cells = 0;
    int radius = max(16,3500000/max(n,1));
    if (!ai.empty()) radius = min(radius,48+max(n,m)/50);
    for (int i = 0; i<n; i++) {
      auto& z = spans[i];
      int center = int((long long) i*m/n);
      if (!ai.empty()) center = lower_bound(bi.begin(),bi.end(),ai[i])-bi.begin();
      z.first = max(z.first,center-radius); z.last = min(z.last,center+radius+1);
      z.offset = cells;
      cells+=max(0,z.last-z.first);
    }
    data.resize(cells);
    for (int k = 0; k<a.size(); k++) for (int l = 0; l<b.size(); l++) {
      float w = e.weight[a.ids[k]]*e.weight[b.ids[l]];
      const auto& s = e.libs[a.ids[k]][b.ids[l]];
      for (int r = 0; r<s.rows(); r++) {
        const auto& z = spans[x[k][r]];
        for (int p = s.off[r]; p<s.off[r+1]; p++) {
          auto h = s.hits[p];
          int c = y[l][h.col];
          if (c>=z.first&&c<z.last) data[z.offset+(c-z.first)]+=w*h.p;
        }
      }
    }
    for (auto& z:spans) if (z.last>z.first) {
      auto p = data.begin()+z.offset;
      average+=*max_element(p,p+(z.last-z.first));
    }
    average/=max(1,min(n,m));
    float extra = .01f*average;
    for (auto& z:spans) if (z.prior>=z.first&&z.prior<z.last)
      data[z.offset+z.prior-z.first]+=extra;
  }
};

// A chain of supported matches represents a complete alignment. Between
// two consecutive matches, one gap run suffices if their diagonals differ,
// none otherwise. All unsupported cells contribute zero.
string expected_path(const Group& a,const Group& b,const Evidence& e,
                                          const vector<int>& ai = {},const vector<int>& bi = {}) {
  int n = a.len(),m = b.len();
  if (!n||!m) return string(n,'A')+string(m,'B');
  Projection mat(a,b,e,ai,bi);
  float open = .1f*mat.average;
  struct Link {int i,j,prev;};
  struct Best {float val = 0; int link = -1;};
  vector<Link> links; links.reserve((n+m)*5);
  vector<Best> last(m),diags(m+n);
  vector<int> first(n+1,m);
  for (int i = n-1; i>=0;--i) first[i] = min(first[i+1],mat.spans[i].first);
  Best top,settled;
  int past = 0;
  for (int i = 0; i<n; i++) {
    auto z = mat.spans[i];
    if (z.first>=z.last) continue;
    // Once all remaining matches lie to the right of a column its best
    // chain can be incorporated permanently in the prefix maximum.
    for (; past<first[i];++past) if (last[past].val>settled.val) settled = last[past];
    Best prefix = settled;
    for (int j = past; j<z.first; j++) if (last[j].val>prefix.val) prefix = last[j];
    auto row = mat.data.data()+z.offset;
    for (int j = z.first; j<z.last; j++) {
      Best old = last[j];
      float p = row[j-z.first];
      if (p>0) {
        Best& d = diags[m+i-j];
        Best curr = prefix;
        curr.val-=open;
        if (d.val>=curr.val) curr = d;
        curr.val+=p;
        links.push_back({i,j,curr.link}); curr.link = links.size()-1;
        if (curr.val>old.val) last[j] = curr;
        d = curr;
        if (curr.val>top.val) top = curr;
      }
      if (old.val>prefix.val) prefix = old;
    }
  }
  int i = n,j = m;
  string path;
  for (int k = top.link; k>=0; k = links[k].prev) {
    int x = links[k].i,y = links[k].j;
    int d = min(i-x-1,j-y-1);
    path.append(i-x-d-1,'A'); path.append(j-y-d-1,'B'); path.append(d+1,'M');
    i = x; j = y;
  }
  int d = min(i,j);
  path.append(d,'M'); path.append(i-d,'A'); path.append(j-d,'B');
  reverse(path.begin(),path.end());
  return path;
}

Group subset(const Group& g,const vector<int>& which,int side,vector<int>& inds) {
  Group o;
  vector<bool>keep(g.len());
  for (int t = 0; t<g.size(); t++) if (which[g.ids[t]]==side) {
    o.ids.push_back(g.ids[t]);
    o.rows.push_back(g.rows[t]);
    for (int k = 0; k<g.len(); k++) if (g.rows[t][k]!='-') keep[k] = true;
  }
  for (int k = 0; k<g.len(); k++) if (keep[k]) inds.push_back(k);
  for (auto& r:o.rows) {
    int p = 0;
    for (int k = 0; k<g.len(); k++) if (keep[k]) r[p++] = r[k];
    r.resize(p);
  }
  return o;
}
// Build and refine an alignment of one position string per track.
Group accurate(const vector<Track>& tracks) {
  int n = tracks.size();
  Evidence e(tracks);
  e.weights();
  if (n>2) {
    e.relax();
    if (n<=40) e.relax();
  }
  // Sparsify once more after propagating support.
  for (int i = 0; i<n; i++) for (int j = 0; j<n; j++) if (i!=j) {
    auto& v = e.libs[i][j];
    int ptr = 0;
    for (int r = 0; r<v.rows(); r++) {
      int lo = v.off[r],hi = v.off[r+1];
      v.off[r] = ptr;
      for (int h = lo; h<hi; h++) if (v.hits[h].p>.003f) v.hits[ptr++] = v.hits[h];
    }
    v.off.back() = ptr; v.hits.resize(ptr);
  }
  Tree tree(e.dist);
  vector<Group> gs(2*n-1);
  vector<int> parent(2*n-1);
  for (int i = 0; i<n; i++) gs[i] = {{i},{string(tracks[i].len(),'X')}};
  for (int i = n; i<2*n-1; i++) {
    auto [x,y] = tree.child[i];
    parent[x] = parent[y] = i;
    gs[i] = combine(gs[x],gs[y],expected_path(gs[x],gs[y],e));
    gs[x].rows.clear(); gs[y].rows.clear();
  }
  Group g = move(gs.back());
  if (n<=2||!refine) return g;

  // Drop one of the root's two equivalent splits. With many profiles,
  // spend more of the budget on the less certain branches.
  vector<int> order;
  for (int i = 2*n-4; i>=0; i--) order.push_back(i);
  if (order.size()>32) {
    auto priority = [&](int i) {
      return tree.height[parent[i]]+.05f*log1pf(min(tree.size[i],n-tree.size[i]));
    };
    stable_sort(order.begin(),order.end(),[&](int a,int b) {return priority(a)>priority(b);});
    order.resize(32);
    sort(order.rbegin(),order.rend());
  }
  for (int id:order) {
    vector<int> part(n),ai,bi;
    for (int i:gs[id].ids) part[i] = 1;
    auto a = subset(g,part,0,ai),b = subset(g,part,1,bi);
    g = combine(a,b,expected_path(a,b,e,ai,bi));
  }
  return g;
}

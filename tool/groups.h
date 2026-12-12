#pragma once

// Restore omitted columns with a common layout for all groups. The
// earliest feasible coordinate for each guide column is determined by
// the spacing required by all clusters whose tracks occupy it.
Group unpack(const vector<Group>& groups,const vector<Track>& tracks,const Group& guide) {
  int m = guide.len();
  vector<int> at(m+1);
  vector<int> last(guide.size(),-1),pos(guide.size(),-1),index(guide.size());
  int cols = 0;
  for (int j = 0; j<=m; j++) {
    for (int h = 0; h<guide.size(); h++) if (j==m||guide.rows[h][j]!='-') {
      int id = guide.ids[h];
      int here = j==m?groups[id].len():tracks[id].columns[index[h]++];
      cols = max(cols,last[h]+here-pos[h]);
      pos[h] = here;
    }
    at[j] = cols;
    if (j<m) {
      for (int h = 0; h<guide.size(); h++) if (guide.rows[h][j]!='-') last[h] = cols;
      cols++;
    }
  }
  Group result;
  for (int h = 0; h<guide.size(); h++) {
    int id = guide.ids[h];
    auto& g = groups[id];
    int r = 0,prev = -1,p = -1;
    vector<int> where(g.len());
    for (int j = 0; j<=m; j++) if (j==m||guide.rows[h][j]!='-') {
      int here = j==m?g.len():tracks[id].columns[r++];
      for (int t = p+1; t<here; t++) {
        // Keep the flanks of inserted segments close to their anchors.
        bool fromRight = (p<0)||(j<m && t-p>here-t);
        where[t] = fromRight?at[j]-(here-t):prev+t-p;
      }
      if (j!=m) where[here] = at[j];
      prev = at[j]; p = here;
    }
    for (int t = 0; t<g.size(); t++) {
      string s(cols,'-');
      for (int k = 0; k<g.len(); k++) s[where[k]] = g.rows[t][k];
      result.ids.push_back(g.ids[t]); result.rows.push_back(move(s));
    }
  }
  return result;
}

// Ensure profiles passed to the quadratic partition calculation fit the
// memory budget. Use full-column progression for unusually large pairs.
bool fits(const vector<Track>& tracks,bool local) {
  long long sum = 0,a = 0,b = 0;
  for (auto& t:tracks) {
    long long len = t.len();
    sum+=len;
    if (len>a) {b = a; a = len;} else b = max(b,len);
  }
  return sum<=(local?15000:27000)&&a*b<=(local?5500000:12500000);
}

Group local_merge(const Tree& tree,int root,int limit) {
  constexpr float close = .94f;
  if (root<N||tree.height[root]<close||limit<2) return progressive(tree,root);
  vector<int> nodes{root};
  while ((int) nodes.size()<limit) {
    auto it = max_element(nodes.begin(),nodes.end(),[&](int a,int b) {
      return tree.height[a]<tree.height[b];
    });
    if (*it<N||tree.height[*it]<close) break;
    auto [x,y] = tree.child[*it];*it = x; nodes.push_back(y);
  }
  vector<Group> groups;
  vector<Track> tracks;
  for (int z:nodes) {
    groups.push_back(progressive(tree,z));
    tracks.emplace_back(groups.back());
  }
  if (!fits(tracks,true)) return progressive(tree,root);
  return unpack(groups,tracks,accurate(tracks));
}

// Cut the word tree into subtrees, favouring resolution in larger and
// more heterogeneous clades. Distinct subtrees can be aligned concurrently.
vector<Group> prealign(int target,int leaf) {
  if (target>=N) {
    vector<Group> g(N);
    for (int i = 0; i<N; i++) g[i] = {{i},{seq[i]}};
    return g;
  }
  Tree tree(affinities(),.14f);
  vector<int> roots{2*N-2};
  vector<float> priority(2*N-1);
  for (int i = N; i<2*N-1; i++)
    priority[i] = powf(max(.0001f,tree.height[i]),2.3f)*powf(tree.size[i],.22f);
  while ((int) roots.size()<target) {
    auto it = max_element(roots.begin(),roots.end(),[&](int x,int y) {return priority[x]<priority[y];});
    auto [l,r] = tree.child[*it];*it = l; roots.push_back(r);
  }
  sort(roots.begin(),roots.end(),[&](int a,int b) {return tree.size[a]>tree.size[b];});
  vector<Group> g(roots.size());
  #pragma omp parallel for schedule(dynamic) if(roots.size()>1)
  for (int i = 0; i<(int) roots.size(); i++) g[i] = local_merge(tree,roots[i],leaf);
  return g;
}

Group align_family() {
  long long residues = 0,largest = 0;
  for (auto& s:seq) {residues+=s.size(); largest = max(largest,(long long) s.size());}
  int cap = N>180?36:64;
  int target = min({N,cap,max(4,int(16500.0*N/max(1LL,residues)))});
  int leaf = clamp(int(1350.0*N/max(1LL,residues)),2,6);
  if (N<=180) leaf = min(10,leaf*2);
  if (const char* p = getenv("TESSERA_GROUPS")) target = clamp(atoi(p),1,target);
  if (largest>2600) leaf = 1;
  if (largest>5000) target = 1;
  vector<Group> groups = prealign(target,leaf);
  if (target==1) return move(groups.front());
  vector<Track> tracks;
  for (auto& g:groups) tracks.emplace_back(g);
  if (!fits(tracks,false)) return progressive(Tree(affinities(),.14f),2*N-2);
  return unpack(groups,tracks,accurate(tracks));
}

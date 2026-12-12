#include <cassert>
#include <cctype>
#include <stdexcept>
#include <map>
#include <functional>
#include <cstdint>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
#include "matrix.h"

vector<string> names,seq;
int N;
using Dist = vector<vector<float>>;

void read_fasta(const char* path) {
  ifstream file(path);
  string s;
  while (getline(file,s)) {
    size_t a = s.find_first_not_of(" \t\r");
    if (a==string::npos) continue;
    size_t b = s.find_last_not_of(" \t\r");
    if (s[a]=='>') {names.push_back(s.substr(a,b-a+1)); seq.emplace_back();}
    else if (!seq.empty()) for (size_t j = a; j<=b; j++) {
      char c = toupper((unsigned char) s[j]);
      if (!strchr("-~.+#",c)) seq.back()+=c;
    }
  }
  N = seq.size();
  if (!N) throw runtime_error("Cannot read input");
}

struct Group {
  vector<int> ids;
  vector<string> rows;
  int size() const{return ids.size();}
  int len() const{return rows.empty()?0:rows.front().size();}
};

Group combine(const Group& a,const Group& b,const string& path) {
  Group out;
  out.ids.reserve(a.size()+b.size());
  out.rows.reserve(a.size()+b.size());
  for (auto g:{&a,&b}) {
    char gap = g==&a?'B':'A';
    for (int t = 0; t<g->size();++t) {
      out.ids.push_back(g->ids[t]);
      string r(path.size(),'-');
      int p = 0;
      for (size_t k = 0; k<path.size(); k++) if (path[k]!=gap) r[k] = g->rows[t][p++];
      assert(p==g->len());
      out.rows.push_back(move(r));
    }
  }
  return out;
}

bool refine = true;
#include "guide.h"
#include "posterior.h"
#include "consistency.h"
#include "merge.h"
#include "groups.h"

int main(int argc,char** argv) {
  if (argc!=4) {
    cerr<<"Usage: run.sh INPUT.fasta OUTPUT.afa THREADS\n";
    return 1;
  }
  omp_set_dynamic(0);
  omp_set_max_active_levels(1);
  omp_set_num_threads(max(1,atoi(argv[3])));
  if (const char* p = getenv("TESSERA_REFINE")) refine = atoi(p)!=0;
  read_fasta(argv[1]);

  // Collapse identical rows for tree construction. Keep a map back to
  // input order so each distinct FASTA header is restored on output.
  vector<int> ids;
  {
    map<string,int> lookup;
    vector<string> unique;
    for (const auto& s:seq) {
      auto [it,fresh] = lookup.emplace(s,(int) unique.size());
      if (fresh) unique.push_back(s);
      ids.push_back(it->second);
    }
    seq.swap(unique); N = seq.size();
  }
  Group out = align_family();
  assert(out.size()==N);
  vector<int> row(N);
  for (int i = 0; i<N; i++) {
    row[out.ids[i]] = i;
#ifndef NDEBUG
    assert((int) out.rows[i].size()==out.len());
    string stripped;
    for (char c:out.rows[i]) if (c!='-') stripped+=c;
    assert(stripped==seq[out.ids[i]]);
#endif
  }
  ofstream f(argv[2]);
  for (size_t i = 0; i<ids.size(); i++) f<<names[i]<<'\n'<<out.rows[row[ids[i]]]<<'\n';
  return f.flush()?0:1;
}

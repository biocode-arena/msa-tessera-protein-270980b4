#pragma once
constexpr float bg[] = {.078,.052,.044,.053,.024,.034,.060,.083,.025,.062,.092,.056,.024,.044,.043,.059,.055,.014,.034,.072};
using Vec = array<float,AA>;

// Represent a column by a distribution over possible ancestral residues
// divided by sqrt(background). Dot products give joint odds.
struct Track {
  vector<int> letters,columns;
  vector<Vec> feature;
  vector<float> occ;
  vector<float> gap,helix,strand;
  int members;
  float diversity;
  int len() const{return letters.size();}
  explicit Track(const Group& g,float coverage = .5f) {
    int n = g.len();
    members = g.size();
    vector<Vec> freq(n);
    vector<float> count(n);
    // Weight near-duplicates by sharing a fixed amount for each residue
    // class at a site. Use only sites covered by a majority of the cluster.
    for (const auto& s:g.rows) for (int i = 0; i<n; i++) {
      if (s[i]=='-') continue;
      int a = code(s[i]);
      if (a<AA) freq[i][a]+=1;
      count[i]+=1;
    }
    if (members>=4) {
      vector<float> w(members,1);
      for (int i = 0; i<n; i++) if (count[i]>=.6f*members) {
        int distinct = 0;
        for (float f:freq[i]) distinct+=f>0;
        for (int t = 0; t<members; t++) {
          int a = code(g.rows[t][i]);
          if (a<AA) w[t]+=count[i]/(distinct*freq[i][a]);
        }
      }
      float scale = members/accumulate(w.begin(),w.end(),0.f);
      for (auto& f:freq) f.fill(0);
      for (int t = 0; t<members; t++) {
        float v = .25f+.75f*w[t]*scale;
        for (int i = 0; i<n; i++) {
          int a = code(g.rows[t][i]);
          if (a<AA) freq[i][a]+=v;
        }
      }
    }
    float ent = 0,len = 0;
    for (int i = 0; i<n; i++) {
      if (count[i]<coverage*members) continue;
      float sum = accumulate(freq[i].begin(),freq[i].end(),0.f);
      int best = max_element(freq[i].begin(),freq[i].end())-freq[i].begin();
      if (sum==0) {
        best = AA;
        copy(bg,bg+AA,freq[i].begin());
      } else {
        for (auto& f:freq[i]) if (f>0) {f/=sum; ent-=f*logf(f);}
        len++;
      }
      letters.push_back(best); columns.push_back(i); occ.push_back(count[i]/members);
    }
    float extra = expf(ent/max(1.f,len))-1;
    diversity = extra/(extra+1.6f);
    feature.resize(letters.size());
    float peak = .5f*diversity;
    static const auto kernel = []() {
      array<Vec,AA> k;
      for (int a = 0; a<AA; a++) for (int b = 0; b<AA; b++)
        k[a][b] = expf(.02302585f*nearMat[max(a,b)][min(a,b)])*sqrtf(bg[b]);
      return k;
    }();
    for (int i = 0; i<this->len(); i++) {
      auto& row = feature[i];
      auto& f = freq[columns[i]];
      for (int j = 0; j<AA; j++) if (f[j]) {
        row[j]+=peak*f[j]/sqrtf(bg[j]);
        for (int k = 0; k<AA; k++) row[k]+=(1-peak)*f[j]*kernel[j][k];
      }
    }
    gap.resize(letters.size()+1,1);
    // A weak local context term. These heuristics do not assign structures.
    if (members==1) {
      constexpr float A[] = {1.1,0,-.92,-.08,-.75,.38,1.38,-1.32,0,.18,.55,.4,1.32,.28,-1.3,-.55,-.42,.23,-.69,.14,0};
      constexpr float B[] = {-.38,-.26,-.35,-1.05,.53,.26,-1.15,-.67,-.34,1.51,.55,-.73,.04,.76,-1.12,-.4,.48,.8,1,1.87,0};
      for (int i = 0; i<this->len(); i++) {
        float a = 0,b = 0;
        for (int k = max(0,i-3); k<min(i+4,this->len()); k++) {
          a+=A[letters[k]]; b+=B[letters[k]];
        }
        helix.push_back(tanhf(.46f*a)); strand.push_back(tanhf(.42f*b));
      }
    }

    for (int i = 0; i<=this->len(); i++) {
      double sum = 0;
      for (int j = max(0,i-3); j<min(this->len(),i+3); j++) {
        int c = letters[j]; sum+=.2*turn[c]*(abs(2*(i-j)-1)<2?1.:.65);
      }
      if (i>0 && i<this->len()) {
        sum+=.9f*(1-min(occ[i-1],occ[i]));
        if (columns[i]-columns[i-1]>1) sum+=.6;
      }
      gap[i] = exp(sum);
    }
  }
};

inline float inner(const Vec& x,const Vec& y) {
  float s = 0;
  for (int k = 0; k<AA; k++) s+=x[k]*y[k];
  return s;
}

// Exact overlapping pattern counts, both strands, all public FASTA paths, separately by assembly.
// One Aho-Corasick pass independent of candidate count. Never bridge a contig or non-ACGT base.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using std::string;
static void need(bool x,const char* s){if(!x)throw std::runtime_error(s);}
static int b(char c){switch(c){case 'a':case 'A':return 0;case 'c':case 'C':return 1;case 'g':case 'G':return 2;case 't':case 'T':return 3;default:return -1;}}
static string rev(const string& s){string v;for(auto i=s.rbegin();i!=s.rend();++i){int x=b(*i);need(x>=0,"non-ACGT pattern");v.push_back("TGCA"[x]);}return v;}
struct Node{int g[4]={0,0,0,0},fail=0,output=0,id=-1;};
int main(int argc,char** argv){try{need(argc==5,"literal-panel PATTERNS FASTA COUNTS PATH_LENGTHS");std::ifstream pats(argv[1]),fa(argv[2]);std::ofstream count(argv[3]),lens(argv[4]);need(pats&&fa&&count&&lens,"cannot open files");std::vector<Node> tr(1);string s;int n=0;while(std::getline(pats,s)){if(!s.empty()&&s.back()=='\r')s.pop_back();need(!s.empty(),"empty pattern");auto rc=rev(s);need(s<=rc,"patterns must be canonical");for(auto& w:std::set<string>{s,rc}){int v=0;for(char c:w){int k=b(c);if(!tr[v].g[k]){int u=tr.size();tr.emplace_back();tr[v].g[k]=u;}v=tr[v].g[k];}need(tr[v].id==-1,"duplicate canonical pattern");tr[v].id=n;}++n;}need(pats.eof()&&n>0,"empty/corrupt patterns");std::queue<int> q;for(int i:tr[0].g)if(i)q.push(i);while(!q.empty()){int v=q.front();q.pop();int f=tr[v].fail;tr[v].output=tr[f].id>=0?f:tr[f].output;for(int k=0;k<4;++k){int u=tr[v].g[k];if(u){tr[u].fail=tr[f].g[k];q.push(u);}else tr[v].g[k]=tr[f].g[k];}}
    std::map<string,std::vector<uint64_t>> totals;std::set<string> paths;string path,axis;uint64_t length=0;int v=0;std::vector<uint64_t>* dest=nullptr;while(std::getline(fa,s)){if(!s.empty()&&s.back()=='\r')s.pop_back();if(s.empty())continue;if(s[0]=='>'){if(dest)lens<<path<<'\t'<<length<<'\n';path=s.substr(1,s.find_first_of(" \t")-1);auto pos=path.rfind('#');need(pos!=string::npos && paths.insert(path).second,"missing or duplicate public path");axis=path.substr(0,pos);auto& t=totals[axis];if(t.empty())t.resize(n);dest=&t;v=0;length=0;continue;}need(dest,"missing FASTA header");length+=s.size();for(char c:s){int k=b(c);if(k<0){v=0;continue;}v=tr[v].g[k];if(tr[v].id>=0)++(*dest)[tr[v].id];for(int o=tr[v].output;o;o=tr[o].output)++(*dest)[tr[o].id];}}need(dest&&fa.eof(),"incomplete FASTA");lens<<path<<'\t'<<length<<'\n';for(auto& t:totals)for(int i=0;i<n;++i)if(t.second[i])count<<i<<'\t'<<t.first<<'\t'<<t.second[i]<<'\n';lens.close();count.close();need(lens&&count,"failed output write");return 0;}catch(const std::exception& e){std::cerr<<"literal-panel: "<<e.what()<<'\n';return 1;}}

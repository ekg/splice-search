// Reuse the tested, strict paired-gzip parser, exact AC matcher and per-mate Q20 handling.
// No control-specific selection. Everything emitted here is restricted host evidence.
#define main legacy_fragment_scan_main
#include "../longitudinal/fragment_scan.cpp"
#undef main
#include <filesystem>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <unordered_set>
namespace fs=std::filesystem;using std::string;using u64=uint64_t;using u128=unsigned __int128;
static void need(bool x,const string& why){if(!x)throw std::runtime_error(why);}
struct Hash128 { size_t operator()(u128 x) const {u64 h=u64(x)^(u64(x>>64)*0x9e3779b97f4a7c15ULL);h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;h=(h^(h>>27))*0x94d049bb133111ebULL;return h^(h>>31);} };
static u128 key63(const string& s){need(s.size()==63,"not a 63 base tile");u128 k=0;for(char b:s){int v=AcAutomaton::code(b);need(v>=0,"invalid tile");k=(k<<2)|v;}return k;}
static int tiles(const char* wanted,const char* nodes,const char* result){
    need(!fs::exists(result),"refuse overwrite");std::ifstream f(wanted),d(nodes,std::ios::binary);std::ofstream o(result);need(f&&d&&o,"missing dictionary input or output");std::unordered_map<u128,int,Hash128> keys;string s;int n=0;
    while(std::getline(f,s)){auto r=revcomp(s);need(s<r,"noncanonical k63");++n;need(keys.emplace(key63(s),n).second&&keys.emplace(key63(r),-n).second,"duplicate tile");}need(f.eof(),"tile read failure");std::vector<uint8_t> seen(n+1);u128 buf[4096];u64 i=0;
    static_assert(__BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__);while(d){d.read((char*)buf,sizeof(buf));auto sz=d.gcount();need(sz%16==0,"partial node");for(int j=0;j<sz/16;++j,++i){if(i==0){need(buf[j]==0,"bad sentinel");continue;}auto it=keys.find(buf[j]);if(it!=keys.end()){int id=std::abs(it->second);need(!seen[id]&&i<INT32_MAX,"duplicate stored node");seen[id]=1;o<<id<<'\t'<<(it->second<0?-int64_t(i):int64_t(i))<<'\n';}}}o.close();need(d.eof()&&o&&i==fs::file_size(nodes)/16,"dictionary IO error");return 0;
}
struct Matcher{LabelTable labels;std::vector<Pattern> pat;AcAutomaton ac;std::unique_ptr<HitScanner> scanner;explicit Matcher(const char* p){string err;need(load_words(p,labels,pat,err),"bad patterns: "+err);ac.build(pat);pat.clear();pat.shrink_to_fit();scanner=std::make_unique<HitScanner>(ac,labels.size());}};
static string token(const string& s){return s.substr(0,s.find_first_of(" \t"));}
static void ids(std::ostream& f,const std::vector<int>& hits,const LabelTable& tab){bool sep=false;for(int id:hits){if(sep)f<<',';f<<tab.names.at(id);sep=true;}}
static int fasta_mode(Matcher& m,const fs::path& path,const fs::path& d){
    std::ifstream f(path);std::ofstream out(d/"hits.tsv"),receipt(d/"counts.tsv");need(f&&out&&receipt,"FASTA io");string h,line,seq;u64 n=0,b=0,pos=0;auto emit=[&](){need(!h.empty()&&!seq.empty(),"empty FASTA record");auto found=m.scanner->scan(seq,string(seq.size(),'I'),0);if(!found.hits.empty()){out<<n<<'\t'<<h<<'\t';ids(out,found.hits,m.labels);out<<'\n';++pos;}++n;b+=seq.size();};while(std::getline(f,line)){if(!line.empty()&&line.back()=='\r')line.pop_back();need(!line.empty(),"empty FASTA line");if(line[0]=='>'){if(!h.empty())emit();h=token(line.substr(1));need(!h.empty(),"empty header");seq.clear();}else{need(!h.empty(),"missing FASTA header");seq+=line;}}if(!h.empty())emit();need(f.eof(),"incomplete FASTA");receipt<<n<<'\t'<<b<<'\t'<<pos<<'\n';out.close();receipt.close();need(out&&receipt,"write failed");return 0;
}
// FASTQ: do not bridge across mates, across mismatches/N, or across low quality bases. Emit
// sparse private evidence for junction words; for parental flanks retain only aggregate pair counts.
static int fastq_mode(Matcher& m,const char* pa,const char* pb,const fs::path& d){
    GzipLines a,b;string err;need(a.open(pa,err)&&b.open(pb,err),"open paired stream");FastqRecord x,y;u64 n=0,qc=0,positives=0,q20[2]={},bases[2]={};std::map<size_t,u64> lens[2];std::vector<u64> count(m.labels.size());std::ofstream out(d/"positive.tsv"),t(d/"label-counts.tsv"),meta(d/"counts.tsv"),sizes(d/"lengths.tsv");need(out&&t&&meta&&sizes,"FASTQ output");
    for(;;){bool e1=false,e2=false;need(read_record(a,x,e1,err)&&read_record(b,y,e2,err),"malformed FASTQ or compressed stream: "+err);need(e1==e2,"unequal EOF");if(e1)break;need(validate_pair_ids(x,y,err),"mate identity mismatch");auto l=m.scanner->scan(x.seq,x.qual,0),r=m.scanner->scan(y.seq,y.qual,1);++n;q20[0]+=l.q20;q20[1]+=r.q20;bases[0]+=x.seq.size();bases[1]+=y.seq.size();++lens[0][x.seq.size()];++lens[1][y.seq.size()];if(!l.qc30&&!r.qc30)continue;++qc;
        auto h=std::move(l.hits);h.insert(h.end(),r.hits.begin(),r.hits.end());std::sort(h.begin(),h.end());h.erase(std::unique(h.begin(),h.end()),h.end());bool hit=false;for(int v:h){++count[v];hit|=m.labels.names[v][0]=='J';}if(!hit)continue;++positives;out<<n<<'\t'<<x.id<<'\t'<<x.seq<<'\t'<<x.qual<<'\t'<<y.seq<<'\t'<<y.qual<<'\t';ids(out,h,m.labels);out<<'\n';
    }need(a.finish(err)&&b.finish(err),"unclosed/corrupt gzip: "+err);for(size_t i=0;i<count.size();++i)t<<m.labels.names[i]<<'\t'<<count[i]<<'\n';meta<<n<<'\t'<<qc<<'\t'<<positives<<'\t'<<bases[0]<<'\t'<<bases[1]<<'\t'<<q20[0]<<'\t'<<q20[1]<<'\n';for(int k=0;k<2;++k)for(auto p:lens[k])sizes<<k+1<<'\t'<<p.first<<'\t'<<p.second<<'\n';sizes.close();meta.close();out.close();t.close();need(out&&t&&meta&&sizes,"FASTQ output failed");return 0;
}
int main(int argc,char**argv){try{
    if(argc==5&&string(argv[1])=="tiles")return tiles(argv[2],argv[3],argv[4]);
    if(argc==5&&string(argv[1])=="fa"){need(fs::create_directory(argv[4]),"require new output directory");Matcher m(argv[2]);return fasta_mode(m,argv[3],argv[4]);}
    if(argc==6&&string(argv[1])=="fq"){need(fs::create_directory(argv[5]),"require new output directory");Matcher m(argv[2]);return fastq_mode(m,argv[3],argv[4],argv[5]);}
    if(argc==3&&string(argv[1])=="serve-fa"){Matcher m(argv[2]);string line;while(std::getline(std::cin,line)){auto p=line.find('\t');need(p!=string::npos&&line.rfind('\t')==p,"bad request");fs::path d=line.substr(p+1);need(fs::create_directory(d),"require new output directory");fasta_mode(m,line.substr(0,p),d);std::cout<<"OK\n"<<std::flush;}need(std::cin.eof(),"bad input");return 0;}
    return fail("tiles CANONICAL_K63 FORWARD128 OUT | fa WORDS FASTA NEW_DIR | serve-fa WORDS | fq WORDS R1 R2 NEW_DIR");
}catch(const std::exception& e){std::fprintf(stderr,"signature_scan: %s\n",e.what());return 1;}}

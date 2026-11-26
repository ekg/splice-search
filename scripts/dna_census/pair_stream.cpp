// Paired FASTQ -> the exact P-record stream accepted by the frozen SYNG scanner.
// No sampling, trimming, coordinate or mapping filters. Verify every member's CRC and the
// publisher MD5 over the actual compressed bytes, in the same pass as the census.
#include <zlib.h>
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <climits>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
using std::string;
static void require(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
class Gz {
    FILE* f; EVP_MD_CTX* ctx; z_stream z{}; std::vector<unsigned char> in,out; size_t a=0,b=0; bool ended=false;
    void refill(){if(z.avail_in)return;size_t n=fread(in.data(),1,in.size(),f);require(!ferror(f),"compressed input read error");if(n){require(EVP_DigestUpdate(ctx,in.data(),n)==1,"digest error");bytes+=n;}z.next_in=in.data();z.avail_in=n;}
    bool fill(){a=b=0;while(!ended && !b){refill();require(z.avail_in!=0,"truncated gzip member");z.next_out=out.data();z.avail_out=out.size();auto before=z.avail_in;int s=inflate(&z,Z_NO_FLUSH);b=out.size()-z.avail_out;if(s==Z_STREAM_END){++members;refill();if(!z.avail_in)ended=true;else require(inflateReset2(&z,31)==Z_OK,"gzip member reset error");}else {require(s==Z_OK && (b || z.avail_in<before),"invalid gzip stream or CRC");}}return b>0;}
public:
    uint64_t bytes=0,members=0;
    explicit Gz(const char* path):f(fopen(path,"rb")),ctx(EVP_MD_CTX_new()),in(1<<18),out(1<<20){require(f,"cannot open compressed input");require(ctx && EVP_DigestInit_ex(ctx,EVP_md5(),nullptr)==1,"MD5 unavailable");require(inflateInit2(&z,31)==Z_OK,"inflate init failed");}
    ~Gz(){inflateEnd(&z);if(f)fclose(f);EVP_MD_CTX_free(ctx);}
    bool line(string& s){s.clear();while(true){if(a==b && !fill()){if(s.empty())return false;break;}const auto* p=out.data()+a;const auto* nl=static_cast<const unsigned char*>(memchr(p,'\n',b-a));size_t n=nl?size_t(nl-p):b-a;require(s.size()+n<1U<<20,"unreasonable FASTQ line");s.append(reinterpret_cast<const char*>(p),n);a+=n;if(nl){++a;break;}}if(!s.empty()&&s.back()=='\r')s.pop_back();return true;}
    string digest(){require(ended && a==b && members,"EOF not verified");unsigned char d[EVP_MAX_MD_SIZE];unsigned n=0;require(EVP_DigestFinal_ex(ctx,d,&n)==1 && n==16,"MD5 finalization failed");const char* x="0123456789abcdef";string s;for(unsigned i=0;i<n;++i){s+=x[d[i]>>4];s+=x[d[i]&15];}return s;}
};
struct Read {string h,seq,plus,qual,id;};
static bool record(Gz& in,Read& r,int side){if(!in.line(r.h))return false;require(r.h.size()>1&&r.h[0]=='@',"missing FASTQ header");require(in.line(r.seq)&&in.line(r.plus)&&in.line(r.qual),"truncated FASTQ record");require(!r.seq.empty()&&r.seq.size()==r.qual.size()&&r.seq.size()<=10000,"invalid FASTQ length");auto sp=r.h.find_first_of(" \t",1);r.id.assign(r.h,1,sp==string::npos?sp:sp-1);require(!r.id.empty(),"empty fragment id");require(!r.plus.empty()&&r.plus[0]=='+'&&(r.plus.size()==1 || r.plus.substr(1)==r.id || r.plus.substr(1)==r.h.substr(1)),"FASTQ plus/header disagreement");if(r.id.size()>2&&r.id[r.id.size()-2]=='/' && isdigit(static_cast<unsigned char>(r.id.back()))){require(r.id.back()=='0'+side,"mate suffix disagrees");r.id.resize(r.id.size()-2);}if(sp!=string::npos){auto i=r.h.find_first_not_of(" \t",sp);if(i!=string::npos && i+1<r.h.size() && (r.h[i]=='1'||r.h[i]=='2') && r.h[i+1]==':')require(r.h[i]=='0'+side,"CASAVA mate role disagrees");}for(unsigned char x:r.seq)require(x>=33&&x<=126,"invalid sequence byte");for(unsigned char x:r.qual)require(x>=33&&x<=126,"invalid base quality");return true;}
int main(int argc,char** argv){try{require(argc==6,"usage: pair-stream R1 R2 MD5_R1 MD5_R2 receipt");Gz a(argv[1]),b(argv[2]);Read r,s;uint64_t n=0,b1=0,b2=0;size_t lo=SIZE_MAX,hi=0;string out;std::vector<char> buf(1<<20);setvbuf(stdout,buf.data(),_IOFBF,buf.size());while(true){bool u=record(a,r,1),v=record(b,s,2);require(u==v,"unbalanced mate EOF");if(!u)break;require(r.id==s.id,"out-of-step mate ids");out.clear();out+="P\t";out+=r.id;out+='\t';out+=r.seq;out+='\t';out+=r.qual;out+='\t';out+=s.seq;out+='\t';out+=s.qual;out+='\n';require(fwrite(out.data(),1,out.size(),stdout)==out.size(),"downstream pipe failed");++n;b1+=r.seq.size();b2+=s.seq.size();lo=std::min({lo,r.seq.size(),s.seq.size()});hi=std::max({hi,r.seq.size(),s.seq.size()});}require(fflush(stdout)==0&&n>0,"empty or broken output");auto h1=a.digest(),h2=b.digest();require(h1==argv[3]&&h2==argv[4],"publisher MD5 mismatch on compressed input");std::ofstream f(argv[5],std::ios::binary);f<<"{\"pairs\":"<<n<<",\"mate_bases\":["<<b1<<","<<b2<<"],\"mate_length_minmax\":["<<lo<<","<<hi<<"],\"compressed_bytes\":["<<a.bytes<<","<<b.bytes<<"],\"gzip_members_crc_checked\":["<<a.members<<","<<b.members<<"],\"compressed_md5\":[\""<<h1<<"\",\""<<h2<<"\"]}\n";f.close();require(bool(f),"receipt write failed");return 0;}catch(const std::exception& e){fprintf(stderr,"paired DNA reader: %s\n",e.what());return 1;}}

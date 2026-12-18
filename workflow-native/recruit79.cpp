// Stream fragments containing a 13-base exact seed of an observed repeat.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
constexpr int k=13;
constexpr std::uint32_t mask=(1u<<(2*k))-1;
std::vector<bool> seen(mask+1u);
int code(char x) {
    switch(x){
    case 'A':case 'a':return 0;
    case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;
    case 'T':case 't':return 3;
    default:return -1;
    }
}
bool hit(const std::string& seq,bool index) {
    std::uint32_t word=0,rc=0;
    int n=0;
    for(char c:seq){
        int v=code(c);
        if(v<0){n=0;word=rc=0;continue;}
        word=((word<<2)|v)&mask;
        rc=(rc>>2)|((3u-v)<<(2*(k-1)));
        if(++n<k) continue;
        if(index){seen[word]=true;seen[rc]=true;}
        else if(seen[word]) return true;
    }
    return false;
}
struct Record {
    std::string id,seq,qual;
    bool read(std::istream& f, int mate) {
        if(!std::getline(f,id)){
            if(!f.eof()) throw std::runtime_error("FASTQ input failure");
            return false;
        }
        std::string plus;
        if(id.empty()||id[0]!='@'||!std::getline(f,seq)||!std::getline(f,plus)||
           !std::getline(f,qual)||plus.empty()||plus[0]!='+'||seq.empty()||qual.size()!=seq.size())
            throw std::runtime_error("invalid four-line FASTQ");
        id=id.substr(1,id.find_first_of(" \t")-1);
        if(id.size()>=2 && id[id.size()-2]=='/' && (id.back()=='1'||id.back()=='2')){
            if(id.back()!='0'+mate) throw std::runtime_error("wrong mate");
            id.resize(id.size()-2);
        }
        if(id.empty()) throw std::runtime_error("empty read id");
        for(char q:qual) if(q<33||q>126) throw std::runtime_error("bad Phred+33 quality");
        for(char b:seq) if(b=='\t'||b=='\r'||b==' ') throw std::runtime_error("invalid sequence");
        return true;
    }
};
}
int main(int argc,char** argv) try {
    if(argc!=4) throw std::runtime_error("recruit79 repeats.txt R1 R2");
    std::ifstream repeats(argv[1]),a(argv[2]),b(argv[3]);
    if(!repeats||!a||!b) throw std::runtime_error("missing input");
    std::string s;
    while(repeats>>s) hit(s,true);
    if(!repeats.eof()) throw std::runtime_error("repeat input failure");
    Record x,y;
    std::uint64_t pairs=0,retained=0,bytes=0;
    while(x.read(a,1)){
        if(!y.read(b,2)||x.id!=y.id) throw std::runtime_error("mate mismatch");
        ++pairs;
        if(!hit(x.seq,false)&&!hit(y.seq,false)) continue;
        bytes+=x.seq.size()+y.seq.size();
        if(++retained>250000||bytes>64000000) throw std::runtime_error("recruitment limit");
        std::cout<<pairs<<'\t'<<x.seq<<'\t'<<x.qual<<'\t'<<y.seq<<'\t'<<y.qual<<'\n';
    }
    if(y.read(b,2)) throw std::runtime_error("extra mate");
    if(!std::cout.flush()) throw std::runtime_error("write error");
    std::cerr<<pairs<<" "<<retained<<"\n";
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}

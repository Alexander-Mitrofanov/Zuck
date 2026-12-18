// Count exact observations of candidate types, collapsed within a fragment.
// Optional assembly FASTAs are scanned independently for label auditing only.
#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct Node {
    array<int,5> next{};
    int fail=0;
    vector<pair<int,bool>> hits;
};
int code(char x) {
    switch(toupper(static_cast<unsigned char>(x))){
        case 'A':return 0; case 'C':return 1; case 'G':return 2;
        case 'T':return 3;case 'N':return 4;default:return -1;
    }
}
struct Obs {
    string word;
    long long n=0,last=-1,qual=0,worst=0;
    set<int> offsets;
    bool source=false;
};
vector<Node> tree(1);
vector<Obs> obs;
void add(const string& s,int i,bool reverse) {
    int u=0;
    for(char c:s){
        int k=code(c);
        if(k<0)throw runtime_error("invalid scan word");
        if(!tree[u].next[k]){
            tree[u].next[k]=tree.size();
            tree.emplace_back();
        }
        u=tree[u].next[k];
    }
    tree[u].hits.emplace_back(i,reverse);
}
void build(){
    queue<int> q;
    for(int u:tree[0].next)if(u)q.push(u);
    while(!q.empty()){
        int u=q.front();q.pop();
        int f=tree[u].fail;
        for(auto item:tree[f].hits)tree[u].hits.push_back(item);
        for(int k=0;k<5;k++){
            int v=tree[u].next[k];
            if(v){tree[v].fail=tree[f].next[k];q.push(v);}
            else tree[u].next[k]=tree[f].next[k];
        }
    }
}
string mate_id(string s,int mate) {
    if(s.empty()||s[0]!='@')throw runtime_error("bad FASTQ header");
    s=s.substr(1,s.find_first_of(" \t")-1);
    if(s.size()>2 && s[s.size()-2]=='/' && (s.back()=='1'||s.back()=='2')){
        if(s.back()!=char('0'+mate))throw runtime_error("wrong mate");
        s.resize(s.size()-2);
    }
    if(s.empty())throw runtime_error("empty ID");
    return s;
}
void scan(ifstream& in,long long pair){
    string s,p,qual;
    if(!getline(in,s)||!getline(in,p)||!getline(in,qual)||p.empty()||p[0]!='+'||s.empty()||s.size()!=qual.size())
        throw runtime_error("bad FASTQ record");
    int u=0;
    for(int i=0;i<int(s.size());i++){
        if(qual[i]<33||qual[i]>126)throw runtime_error("quality range");
        int k=code(s[i]);u=k<0?0:tree[u].next[k];
        for(auto [id,rev]:tree[u].hits){
            auto &o=obs[id];
            if(o.last==pair)continue;
            int start=i+1-int(o.word.size()),low=100;
            o.last=pair;++o.n;
            o.offsets.insert(rev?int(s.size())-i-1:start);
            for(int j=start;j<=i;j++){int score=qual[j]-33;o.qual+=score;low=min(low,score);}
            o.worst+=low;
        }
    }
}
int main(int argc,char** argv)try {
    if(argc<4)throw runtime_error("scan78 words R1 R2-or-dash [assembly ...]");
    ifstream words(argv[1]);string word;
    if(!words)throw runtime_error("word list missing");
    while(words>>word){
        string rc;
        for(auto it=word.rbegin();it!=word.rend();it++){
            int n=code(*it);
            if(n<0)throw runtime_error("invalid word");
            rc+="TGCAN"[n];
        }
        if(rc<word)throw runtime_error("noncanonical word");
        int id=obs.size();obs.emplace_back();obs.back().word=word;
        add(word,id,false);if(rc!=word)add(rc,id,true);
    }
    build();
    ifstream left(argv[2]),right;
    bool paired=string(argv[3])!="-";
    if(paired)right.open(argv[3]);
    if(!left||(paired&&!right))throw runtime_error("absent FASTQ");
    string a,b;long long n=0;
    while(getline(left,a)){
        string id=mate_id(a,1);
        scan(left,n);
        if(paired){
            if(!getline(right,b)||id!=mate_id(b,2))throw runtime_error("mate mismatch");
            scan(right,n);
        }
        ++n;
    }
    if(!left.eof()||(paired&&(getline(right,b)||!right.eof())))throw runtime_error("read length mismatch");
    for(int j=4;j<argc;j++){
        ifstream fa(argv[j]);
        if(!fa)throw runtime_error("missing audit FASTA");
        int u=0;
        while(getline(fa,a)){
            if(!a.empty()&&a[0]=='>'){u=0;continue;}
            for(char ch:a){
                if(isspace(static_cast<unsigned char>(ch)))continue;
                int k=code(ch);u=k<0?0:tree[u].next[k];
                for(auto hit:tree[u].hits)obs[hit.first].source=true;
            }
        }
        if(!fa.eof())throw runtime_error("audit FASTA read failure");
    }
    cout<<"word\tfragments\toffsets\tqmean\tqmin\tpresent\n"<<setprecision(12);
    for(const auto& o:obs)cout<<o.word<<'\t'<<o.n<<'\t'<<o.offsets.size()<<'\t'
        <<(o.n?double(o.qual)/o.n/o.word.size():-1)<<'\t'<<(o.n?double(o.worst)/o.n:-1)<<'\t'<<o.source<<'\n';
    cerr<<n<<'\n';return 0;
} catch(const exception& e){cerr<<e.what()<<'\n';return 1;}

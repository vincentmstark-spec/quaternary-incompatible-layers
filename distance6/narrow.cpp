// Enumerate eight-symbol layers of distance six, by counts 6,5,5,5 in every position.
// Input is produced by seed.py. All supplied symmetries are checked on the seed.
// The program writes only actual word lists, each transformed by an isometry.
// Usage: family seeds.txt out.txt size [first [stride [end]]]
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using Code = vector<int>;
using U = uint64_t;
using Pair = __uint128_t;
using Count = unsigned long long;
constexpr int K = 26;
constexpr int N = K*64;
constexpr int col(int w,int j){return (w>>(2*j))&3;}
int distance4(int x,int y){
    unsigned t=x^y;
    return popcount((t|(t>>1))&0x5555u);
}
void require(bool b,const char* msg){if(!b)throw runtime_error(msg);}
int parse(const string& s){
    int a=0;
    for(char ch:s){
        require(ch>='0'&&ch<='3',"symbol");
        a=4*a+ch-'0';
    }
    return a;
}
string show(int a){
    string s(8,'0');for(int j=0;j<8;j++)s[7-j]+=col(a,j);return s;
}
void check(const Code& a){
    for(int i=0;i<int(a.size());i++)for(int j=0;j<i;j++)
        require(distance4(a[i],a[j])>=6,"invalid code");
}
// A cheap isometry, with no assertion that it is canonical. The map key is
// the entire sorted list of images. Choosing any order within ties is safe.
Code relabel(Code a){
    vector<U> r(a.size());
    for(int i=0;i<int(a.size());i++)
        for(int y:a)r[i]+=1ULL<<(6*distance4(a[i],y));
    U scores[8][4]={};
    for(int iter=0;iter<5;iter++){
        for(auto& row:scores)for(U& s:row)s=0;
        for(int i=0;i<int(a.size());i++)
            for(int j=0;j<8;j++)scores[j][col(a[i],j)]+=(r[i]+41)*(r[i]+43);
        for(auto& row:scores){
            U p=1;for(U s:row)p*=2*s+1;
            for(auto& x:row)x=rotl(x,19)^p;
        }
        for(int i=0;i<int(a.size());i++){
            U p=1;
            for(int j=0;j<8;j++)p*=scores[j][col(a[i],j)]*2+1;
            r[i]=rotl(r[i],11)^p;
        }
    }
    using Item=pair<U,int>;
    int sub[8][4];array<pair<array<U,4>,int>,8> place{};
    for(int j=0;j<8;j++){
        array<Item,4> b;
        for(int t=0;t<4;t++)b[t]={scores[j][t],t};
        sort(b.begin(),b.end());
        for(int t=0;t<4;t++){sub[j][b[t].second]=t;place[j].first[t]=b[t].first;}
        place[j].second=j;
    }
    sort(place.begin(),place.end());
    for(int& x:a){
        int y=0;
        for(auto& p:place){int j=p.second;y=4*y+sub[j][col(x,j)];}
        x=y;
    }
    sort(a.begin(),a.end());
    return a;
}
// Convert a permutation of rows to a verified isometry of the seven positions.
struct Action{
    int j[7];int p[7][4];
    int operator()(int x)const{
        int y=0;for(int i=0;i<7;i++)y|=p[i][col(x,i)]<<(2*j[i]);return y;
    }
    Action(const Code& a,string perm){
        int h=a.size();string s=perm;sort(s.begin(),s.end());
        require(s==string("012345678").substr(0,h),"row permutation");
        int used=0;
        for(int i=0;i<7;i++){
            j[i]=-1;
            for(int k=0;k<7;k++)if(!(used>>k&1)){
                bool ok=true;int taken=0;
                fill(p[i],p[i]+4,-1);
                for(int z=0;z<h;z++){
                    int x=col(a[z],i),y=col(a[perm[z]-'0'],k);
                    if(p[i][x]!=-1){if(p[i][x]!=y)ok=false;}
                    else if(taken>>y&1)ok=false;
                    p[i][x]=y;taken|=1<<y;
                }
                if(!ok)continue;
                for(int& y:p[i])if(y<0){
                    y=countr_zero(unsigned(15^taken));taken|=1<<y;
                }
                j[i]=k;used|=1<<k;break;
            }
            require(j[i]>=0,"no axis");
        }
        for(int z=0;z<h;z++)require((*this)(a[z])==a[perm[z]-'0'],"symmetry");
    }
};
struct Set{
    alignas(32) U d[K]{};
    Set operator&(const Set& y)const{
        Set r;for(int i=0;i<K;i++)r.d[i]=d[i]&y.d[i];return r;
    }
    void add(int v){d[v/64]|=U(1)<<(v%64);}
    void clear(int v){d[v/64]&=~(U(1)<<(v%64));}
    int size()const{int c=0;for(auto b:d)c+=popcount(b);return c;}
};
int first(U v){return countr_zero(v);}
int first(Pair v){return U(v)?first(U(v)):64+first(U(v>>64));}
int card(U v){return popcount(v);}
int card(Pair v){return popcount(U(v))+popcount(U(v>>64));}
U pack(U x,U m){
#ifdef __BMI2__
    return _pext_u64(x,m);
#else
    U q=0,bit=1;
    while(m){if(x&(m&-m))q|=bit;m&=m-1;bit<<=1;}
    return q;
#endif
}
struct Run{
    int target=24,h,b,c,d;
    Code A,items;
    int seq[3][9]{};
    Set later,same[N],across[N];
    Count firsts=0,joins=0,raw=0,rare=0;
    map<Code,Count> result;
    void emit(){
        Code z;
        for(int w:A)z.push_back(4*w);
        int cp[3][5];
        for(int i=0;i<3;i++){
           for(int j=0;j<5;j++)cp[i][j]=seq[i][j];
           sort(cp[i],cp[i]+5);
        }
        if(cp[2][0]<cp[1][0])swap(cp[1],cp[2]);
        for(int i=0;i<3;i++)for(int j=0;j<5;j++)z.push_back(4*items[cp[i][j]]+i+1);
        require(int(z.size())==target,"wrong size");
        for(int j=1;j<=7;j++){
            int f[4]={};for(int w:z)if(++f[col(w,j)]>h)return;
            for(int v:f)if(v<5)return;
        }
        check(z);raw++;result[relabel(z)]++;
    }
    using Freq=__uint128_t;
    static constexpr Freq unit=~Freq(0)/15;
    Freq base=0,feature[N];Set bucket[28];Count calls[13]={};
    static int tail(Freq f){return U(f)?countr_zero(U(f)):64+countr_zero(U(f>>64));}
    static Set both(const Set& x,const Set& y){
        Set z;for(int i=0;i<K;i++)z.d[i]=x.d[i]|y.d[i];return z;
    }
    // On reaching a bucket, at least five letters must eventually coincide.
    // Branch on its least still-used member. If there is a fixed bucket and
    // its count is still below five, it must be used again.
    void fill(Set u,Set v,int x,int y,Freq f,int force=-1){
        calls[x+y]++;
        if(f&(unit<<3))return;
        if(x+y==10){emit();return;}
        if(x==5)u=Set{};
        if(y==5)v=Set{};
        auto w=both(u,v);
        int best=0,ix=-1;
        Set cand;
        if(force>=0){
           ix=force;cand=w&bucket[ix];
        }else{
           // f in 0..7. 4 means still at least one missing in this cell.
           Freq todo=(f&~(f<<1)&~(f<<2))&(unit<<2);

           best=999;
           while(todo){
                int j=tail(todo)/4;todo&=todo-1;
                int r=5-int(f>>(j*4)&15);
                Set p=w&bucket[j];
                int n=p.size();if(n<r)return;
                int cost=2*n-(r==2?3:0);
                if(cost<best)best=cost,cand=p,ix=j;
           }
           if(ix<0){
               int j=-1;for(int h=0;h<28;h++)if(((f>>(4*h))&15)<5){j=h;break;}
               ix=j;
               cand=ix>=0?w&bucket[ix]:w;
           }
        }
        int more=(ix>=0&&int(f>>(4*ix)&15)<4)?ix:-1;
        for(int j=0;j<K;j++)while(cand.d[j]){
            int k=64*j+countr_zero(cand.d[j]);cand.d[j]&=cand.d[j]-1;
            U m=U(1)<<(k%64);bool cu=u.d[j]&m,cv=v.d[j]&m;
            u.d[j]&=~m;v.d[j]&=~m;
            if(cu){
                seq[1][x]=k;
                fill(u&same[k],v&across[k],x+1,y,f+feature[k],more);
            }
            if(cv&&x+y){
                seq[2][y]=k;
                fill(u&across[k],v&same[k],x,y+1,f+feature[k],more);
            }
        }
    }
    template<class W> struct Narrow {
        Run& r;
        const Set& total;
        int id[128],offset[K],ix[K],nz=0,m=0;
        W good{},same[128],across[128],mask[28];
        W shrink(const Set& q)const{
            W a=0;
            for(int j=0;j<nz;j++){
                int k=ix[j];
                a|=W(pack(q.d[k],total.d[k]))<<offset[j];
            }
            return a;
        }
        Narrow(Run& R,const Set& a,Freq f):r(R),total(a){
            for(int i=0;i<K;i++)if(a.d[i]){
                ix[nz]=i;offset[nz++]=m;
                for(U t=a.d[i];t;t&=t-1)id[m++]=64*i+first(t);
            }
            require(m>0&&m<=int(sizeof(W)*8),"compressed range");
            for(int j=0;j<28;j++)mask[j]=shrink(r.bucket[j]);
            W all=~W(0)>>(sizeof(W)*8-m);
            go(all,all,0,0,f,-1);
        }
        void go(W a,W b,int x,int y,Freq f,int force){
            if((f+unit)&(unit<<3))return;
            if(x+y==10){r.emit();return;}
            if(x==5)a=0;
            if(y==5)b=0;
            W w=a|b;
            if(card(w)<10-x-y||card(a)<5-x||card(b)<5-y)return;
            int ix=force;W cand;
            if(ix>=0)cand=w&mask[ix];
            else{
                // f<=4 at each required cell. At most one column count
                // per position may ultimately be six.
                Freq todo=~(f+unit*3)&(unit<<3)&((Freq(1)<<112)-1);
                int best=1000;cand=w;
                while(todo){
                    int j=tail(todo)/4;todo&=todo-1;
                    int need=5-int(f>>(4*j)&15);
                    W q=w&mask[j];int n=card(q);
                    if(n<need)return;
                    int cost=3*(n-need)-need;
                    if(cost<best)best=cost,cand=q,ix=j;
                }
            }
            int next=(ix>=0&&int(f>>(4*ix)&15)<4)?ix:-1;
            while(cand){
                int j=first(cand),k=id[j];cand&=cand-1;
                W bit=W(1)<<j;
                if(!(good&bit)){
                    same[j]=shrink(r.same[k]);across[j]=shrink(r.across[k]);good|=bit;
                }
                bool ca=a&bit,cb=b&bit;
                a&=~bit;b&=~bit;
                if(ca){
                    r.seq[1][x]=k;
                    go(a&same[j],b&across[j],x+1,y,f+r.feature[k],next);
                }
                if(cb&&x+y){
                    r.seq[2][y]=k;
                    go(a&across[j],b&same[j],x,y+1,f+r.feature[k],next);
                }
            }
        }
    };
    void finish(const Set& avail){
        firsts++;
        int m=avail.size();if(m<10)return;
        Freq f=base;
        for(int t=0;t<5;t++)f+=feature[seq[0][t]];
        if(m<=64)Narrow<U>(*this,avail,f);
        else if(m<=128)Narrow<Pair>(*this,avail,f);
        else{rare++;fill(avail,avail,0,0,f);}
    }
    void second(const Set& in,const Set& avail,int from,int t){
        Set z=in;
        for(int j=from;j<K;j++)while(z.d[j]){
            int k=64*j+first(z.d[j]);z.clear(k);
            seq[0][t]=k;
            if(t+1==b){finish(avail&across[k]);continue;}
            auto s=z&same[k];if(s.size()<b-t-1)continue;
            second(s,avail&across[k],j,t+1);
        }
    }
    void solve(int seed,const vector<Action>& aut){
        double start=double(clock())/CLOCKS_PER_SEC;
        h=A.size();
        require(target==21&&h==6,"allowed size");
        if(4*h<target)return;
        require(h>=6,"section size");
        int taken[16384]={};Code roots;
        // Make each orbit an interval of indices. Automorphisms supplied by
        // seed.py form the stabilizer, but also verify each interval directly.
        vector<bool> ok(16384,true);
        for(int i=0;i<16384;i++)for(int x:A)if(distance4(x,i)<5)ok[i]=false;
        for(int x=16383;x>=0;x--)if(ok[x]&&!taken[x]){
            roots.push_back(items.size());
            items.push_back(x);taken[x]=1;
            for(auto& a:aut){
                int y=a(x);require(ok[y],"image not allowed");
                if(!taken[y]){items.push_back(y);taken[y]=1;}
            }
        }
        const int n=items.size();require(n<=N,"candidate overflow");
        // If roots came from a generating subset instead of a group, an orbit
        // could straddle intervals. Check that all supplied maps respect them.
        int loc[16384]={},k=0;
        for(int i=0;i<n;i++){if(k+1<int(roots.size())&&i==roots[k+1])k++;loc[items[i]]=k;}
        for(int x:items)for(auto& a:aut)require(loc[x]==loc[a(x)],"orbit");
        for(int i=0;i<n;i++){
            later.add(i);
            for(int j=0;j<n;j++){
               int z=distance4(items[i],items[j]);
               if(z>=5)across[i].add(j);
               if(z>=6)same[i].add(j);
            }
        }
        for(int x:A)for(int j=0;j<7;j++)base+=Freq(1)<<(4*(4*j+col(x,j)));
        for(int i=0;i<n;i++){
           feature[i]=0;
           for(int j=0;j<7;j++){
              int p=4*j+col(items[i],j);bucket[p].add(i);
              feature[i]|=Freq(1)<<(4*p);
           }
        }
        int last=-1;
        for(int v:roots){

            while(last<v)later.clear(++last);
            seq[0][0]=v;
            b=5;
            second(later&same[v],later&across[v],v/64,1);
        }

        cout<<seed<<" m "<<h<<" orbit roots "<<roots.size()<<" residual "<<n<<" first "<<firsts<<" joins "<<joins<<" wide "<<rare<<" raw "<<raw<<" stored "<<result.size()<<" cpu "<<double(clock())/CLOCKS_PER_SEC-start<<endl;
    }
};
int main(int argc,char** argv){
    if(argc<4)return 1;
    ifstream in(argv[1]);ofstream out(argv[2]);require(in&&out,"file access");
    int target=stoi(argv[3]),first=argc>4?stoi(argv[4]):0,step=argc>5?stoi(argv[5]):1,end=argc>6?stoi(argv[6]):999;
    int seed,h;Count emitted=0,stored=0;
    while(in>>seed>>h){
        Run r;r.target=target;
        for(int j=0;j<h;j++){string s;in>>s;require(s.size()==7,"word length");r.A.push_back(parse(s));}
        check(r.A);int cnt;in>>cnt;vector<Action> aut;
        for(int i=0;i<cnt;i++){string s;in>>s;aut.emplace_back(r.A,s);}
        require(bool(in),"incomplete input");
        if(seed<first||seed>=end||(seed-first)%step)continue;
        r.solve(seed,aut);emitted+=r.raw;stored+=r.result.size();
        for(auto& [w,c]:r.result){
           out<<c;
           for(int x:w)out<<" "<<show(x);
           out<<"\n";
        }
        out.flush();require(bool(out),"write");
    }
    require(in.eof(),"trailing data");
    cout<<"emitted "<<emitted<<" stored "<<stored<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
}


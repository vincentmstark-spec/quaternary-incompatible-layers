// Extend a list of size-25 layers to every possible size up to maximality.
// It suffices to start with the large-section and repeated-seven families:
// a 28-word layer has a section of size >=8, or an entire column 7,7,7,7.
// Keep eight in the first case. In the second, delete three from one section.
#define LARGE25_LIBRARY
#include "large25.cpp"
using Table=map<Code,Count>;
Table table[2];
Count counts[37]={};
int highest=0;
void grow(Code& a,const Code& w){
    int n=a.size();
    require(n<=36,"size");
    highest=max(highest,n);
    counts[n]++;
    if(n==28||n==29){
        check(a);table[n-28][relabel(a)]++;
    }
    for(int i=0;i<int(w.size());i++){
        Code u;int x=w[i];a.push_back(x);
        for(int j=0;j<i;j++)if(distance4(w[j],x)>=5)u.push_back(w[j]);
        grow(a,u);a.pop_back();
    }
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    for(int t=1;t<=2;t++){
        ifstream in(argv[t]);require(bool(in),"read");
        Count z=0;
        while(in>>z){
           Code w,a;
           for(int j=0;j<25;j++){
              string s;in>>s;require(s.size()==7,"width");
              int x=0;for(char c:s){require(c>='0'&&c<='3',"alphabet");x=x*4+c-'0';}
              a.push_back(x);
           }
           check(a);
           for(int x=0;x<16384;x++){
              bool take=true;
              for(int y:a)if(distance4(x,y)<5){take=false;break;}
              if(take)w.push_back(x);
           }
           grow(a,w);
        }
        require(in.eof(),"format");
    }
    for(int i=25;i<=highest;i++)cout<<"size "<<i<<" placements "<<counts[i]<<endl;
    for(int j=0;j<2;j++){
        ofstream out(argv[j+3]);
        for(auto& [a,h]:table[j]){
           out<<h;for(int x:a)out<<" "<<show(x);out<<"\n";
        }
        out.close();require(bool(out),"output");
        cout<<"size "<<28+j<<" stored "<<table[j].size()<<endl;
    }
    if(highest!=32)throw logic_error("unexpected maximum layer size");
}

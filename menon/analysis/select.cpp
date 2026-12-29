#include <cstdint>
#include <cstdlib>
extern "C" long long consume(const char *p,long long N,const int32_t *remap,int nr,int nc,int cols,int32_t *out){
    const char *end=p+N;
    long long entries=0;
    while(p<end){
        int a=0,b=0,c=0;
        while(p<end&&*p<=' ')++p;
        if(p==end)break;
        while(p<end&&*p>='0'&&*p<='9'){a=a*10+*p-'0';++p;}
        while(p<end&&*p<=' ')++p;
        while(p<end&&*p>='0'&&*p<='9'){b=b*10+*p-'0';++p;}
        while(p<end&&*p<=' ')++p;
        while(p<end&&*p>='0'&&*p<='9'){c=c*10+*p-'0';++p;}
        if(a<=0||b<=0||c<=0||a>nr||b>nc||(p<end&&*p>' '))return -1;
        int loc=(b-1)*cols;out[loc]+=c;out[loc+1]++;
        int f=remap[a-1];
        if(f>=0)out[loc+2+f]+=c;
        ++entries;
    }
    return entries;
}

#include "boundary.hpp"
int main(int argc,char** argv){
    assert(argc==2);flint_set_num_threads(1);setup();parse(argv[1]);
    // The conjugate polar pair is only needed by one spinless control.
    for(auto x:inputs.at("E20_E22")){
        swap(x.a,x.b);if(x.f==3||x.f==4)x.f=7-x.f;
        inputs["E20_E2-2"].push_back(x);
    }
    const auto& jj=solve4({"J10","J10"});
    F q=coeff(jj,Phi,2,1);insist(q==-3,"Kerr quadrupole");
    Bundle kerr={{1,&solve4({"J10"})},{2,&solve4({"J10"})},{3,&jj}};
    insist(!ricCheck<4>(kerr,F(3,7),3,false)&&!ricCheck<4>(kerr,F(4,19),4,false),"Kerr Ricci");
    cout<<"Kerr "<<q<<endl;
    for(vector<string> a:vector<vector<string>>{{"J10","E20","B30"},{"J10","E22","B3-2"},{"E20","E20","E20"},{"E20","E22","E2-2"}})
        for(int i=a[0]=="J10";i<3;i++)insist(!response(a,i),"linear or spinless control");
    vector<string> in={"J10","","",""};
    set<string> printed;
    while(cin>>in[1]>>in[2]>>in[3]){
        auto a=lower(in);int n=Field(in).w+1;
        SP(i)if(printed.insert(in[i+1]).second){
            auto& t=*a.at(2<<i);
            cout<<"leg "<<in[i+1]<<" "<<coeff(t,t.odd?Axial:Phi,t.d,0)<<" "<<leading(t,t.odd?Axial:Size,t.d,0)<<endl;
        }
        auto horizon=atEdge(a);
        Triple r;SP(i)r[i]=response(in,i+1);
        for(F z:{F(3,7),F(4,19),F(100,101)}){
            auto f=fullFlux(a,z,n);
            cout<<"flux "<<name(in)<<" "<<z;
            SP(i){
                insist(f[i]==-4*(r[(i+1)%3]-r[(i+2)%3]),"flux vs responses");
                insist(f[i]==horizon[i],"flux vs horizon");
                cout<<" "<<f[i];
            }
            cout<<endl;
        }
        for(int b:{7,11,13}){
            Bundle src;int j=1;for(int k:{1,2,4,8})if(b&k){for(int i=0;i<j;i++){
                int old=k,t=1;for(int q:{1,2,4,8})if(q<k&&(b&q)){if(i&t)old+=q;t*=2;}
                src[i+j]=a.at(old);
            }j*=2;}
            int neg=ricCheck<8>(src,F(3,7),2,true);
            insist(neg>0,"Ricci mutation");
            // Two independent off-grid rational (cos theta, sin theta) pairs.
            int bad=ricCheck<8>(src,F(3,7),10,false)+ricCheck<8>(src,F(4,19),11,false);
            insist(!bad,"full Ricci");cout<<"Ricci "<<name(in)<<" "<<b<<" "<<bad<<" "<<neg<<endl;
        }
    }
    insist(!mismatches,"dimensional fields");cout<<"matched "<<data4.size()<<endl;
}

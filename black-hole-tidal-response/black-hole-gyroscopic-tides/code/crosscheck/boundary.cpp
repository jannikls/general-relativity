// Test the substitutions for the missing complementary triple directly.
// Give it arbitrary jets, separate from the solved pair system. Compare
// its *linear* Ricci contribution and its EH pairing with the test mode.
#define main unused_solver
#include "bulk.cpp"
#undef main
int main(){
    M=3;flint_set_num_threads(1);init();
    Vec grid;
    for(int i=1;i<=16;i++){ grid.push_back(Q(i,21));grid.push_back(Q(-i,21)); }
    auto weights=lagrange(grid);
    int tests=0;
    for(int l=2;l<=8;l++)for(bool odd:{false,true})for(int m:{0,l,-1}){
        Id test(string(odd?"B":"E")+to_string(l)+to_string(m));
        Q nrm=norm(l,m),lambda=l*(l+1),b=transfer(test);
        Q P0(l+1,7),a0(2*m+1,13),res(3*l-1,11);
        Q ric=odd?nrm*(lambda-2)*res/16:nrm*(a0/2-P0);
        Q want=odd?(0-lambda)*nrm*b*res/4:4*b*ric;
        Vec f(grid.size()),g(grid.size());
        for(int i=0;i<int(grid.size());i++){
            Q h=grid[i],r=1+h;
            auto in=incident(test,r);
            for(auto& p:angles){
                Data t;
                for(auto& [key,v]:in)field(t,p,1,l,m,key.second,v);
                if(odd){
                    Jet u={};add(u,powerJet(h,-1),res);
                    add(u,powerJet(h,0),Q(9,5));add(u,powerJet(h,1),Q(-1,4));
                    field(t,p,2,l,-m,Z,u);
                }else{
                    field(t,p,2,l,-m,P,{P0+3*h,3,0});
                    field(t,p,2,l,-m,A,{a0-h,-1,0});
                    field(t,p,2,l,-m,B,{7+h*h,2*h,2});
                }
                Curvature c(t,r,p.x,true);
                auto& y=p.Y(l,m);
                Q u=odd?(-m*y.y[0]*c.ric[3][1].c[2]+y.y[1]*c.ric[3][2].c[2]):
                        h*(p.s*y.y[1]*c.ric[0][1].c[2]-m*y.y[0]*c.ric[0][2].c[2]/p.s);
                f[i]+=p.w*u/lambda;
                g[i]+=p.w*c.current(1,2);
            }
        }
        for(auto* vals:{&f,&g}){
            Vec coeff(grid.size());
            LOOP(i,int(grid.size()))LOOP(j,int(grid.size()))
                coeff[j]+=weights[i][j]*(*vals)[i]*pw(grid[i],4)*pw(2+grid[i],8);
            for(int j:{0,1,2,3,31})assert(!coeff[j]);
            auto expect=vals==&f?ric:want;
            if(!(coeff[4]==256*expect)){cerr<<test.name<<" "<<(vals==&f?"Ric":"pair")<<" "<<coeff[4]/256<<" vs "<<expect<<endl;abort();}
        }
        cout<<"terminal "<<test.name<<" "<<ric<<" "<<want<<endl;tests++;
    }
    cout<<"terminal pairs "<<tests<<endl;
    flint_cleanup_master();
}

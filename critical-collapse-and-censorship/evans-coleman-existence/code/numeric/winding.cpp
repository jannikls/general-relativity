// Ball-valued Fourier interpolation followed by independent angle and ray counts.
#include <certified/engines/e2_contour_homotopy.hpp>
#include <flint/acb_dft.h>
#include <certified/v5/validated_kernel.hpp>
#include <iostream>
using namespace certified;
using C=Acb;
using R=Arb;
C root(int i,int m){
    C z=2*C(i)/m,v;
    acb_exp_pi_i(v.v,z.v,precision);
    return v;
}
C expc(C x){C z;acb_exp(z.v,x.v,precision);return z;}
C conjc(C x){C z;acb_conj(z.v,x.v);return z;}
R angle(C x){R z;acb_arg(z.v,x.v,precision);return z;}
struct Grid{
    int m;
    C center;
    R r,err,margin,peak,total;
    struct Sample { C z; R e,d; };
    std::vector<Sample> samples;
    AcbPoly poly;
    int leaves=0,jumps=0;
    R bottom;
    bool reverse,insert;
    C phase;
    Grid(int len, int top, R height0, R height1, R radius0, const std::string& mode):
        m(len),center(R(9)/2,(height0+height1)/2),r(radius0),bottom(height0),
        reverse(mode=="reverse"||mode=="negative"),insert(mode=="positive"||mode=="negative"),
        phase(reverse?C(0,1):C(1)){
        require(mode=="normal" || mode=="mutate" || reverse || insert,"unknown test");
        require(m%4==0,"cardinal grid");
        require(m>=256 && m<=4000000 && 0<top && top<m-100,"DFT length");
        require(r>0 && height0>0 && height1>height0 && center.im()>2*r,"disk");
        std::string row;
        C check=0;
        acb_ptr input=_acb_vec_init(m),output=_acb_vec_init(m);
        // F < 2^top on the doubled disk, full Cauchy charge 4F 2^-m.
        err=1;
        arb_mul_2exp_si(err.v,err.v,top+2+int(insert)-m);
        for(int i=0;i<m;i++){
            require(bool(std::getline(std::cin,row)),"short data");
            auto sep=row.find(';');
            require(sep!=std::string::npos,"missing separator");
            C v{R(row.substr(0,sep)),R(row.substr(sep+1))};
            // The test function z*F(z) costs one extra bit on |z|<=2.
            if(insert)v=v*root(i,m);
            // Distances use the physical, unrotated sample indexing in both runs.
            C node=center+C(r)*root(i,m);
            R d=0;
            for(const auto& a:{-R(1)/1000-node.re(),node.re()-R(89)/10,
                               height0-node.im(),node.im()-height1})
                d=std::max(d,lower(a));
            samples.push_back({node,radius(v),d});
            total=total+radius(v);
            C w=mid(v);
            int j=reverse?(i+3*m/4)%m:i;
            acb_set(input+j,w.v);
            check=check+w*root(-j,m);
        }
        require(!std::getline(std::cin,row),"extra data");
        acb_dft(output,input,m,precision);
        require(acb_overlaps(output+1,check.v),"DFT sign");
        for(int i=0;i<m;i++){
            C w;acb_div_ui(w.v,output+i,m,precision);
            require(w.finite(),"transform");
            if(i<384){
                C b=mid(w);
                acb_poly_set_coeff_acb(poly.v,i,b.v);
                err=err+radius(w);
            }else err=err+abs(w);
        }

        err=upper(err);
        // The retained polynomial plus error must recover the cardinal samples.
        for(int i=0;i<4;i++){
            int j=reverse?((i+3)%4)*(m/4):i*(m/4);
            C prediction=inflate(val(root(i,4)/phase),upper(err+total));
            require(acb_overlaps(prediction.v,input+j),"grid phase");
        }
        _acb_vec_clear(input,m);_acb_vec_clear(output,m);
        if(mode=="mutate")err=power(2,top+32);
        require(err.finite()&&err>0,"invalid radius");
    }
    C coord(C s)const{return (s-center)/(C(r)*phase);}
    C val(C z)const{
        C y;acb_poly_evaluate(y.v,poly.v,z.v,precision);return y;
    }
    R charge(const C& b,const R& half)const{
        R t=err,scale=upper(2*r/m);
        for(const auto& a:samples){
            R d=std::max(a.d,lower(abs(a.z-b)-half));
            // Use one if positive separation cannot be established.
            R weight=d>scale?upper(scale/d):R(1);
            t=t+a.e*weight;
        }
        return upper(t);
    }
    R edge(C z,C w,C l,C h,int depth){
        require(depth<=24 && leaves<50000,"unresolved edge");
        C b=(z+w)/2,t=coord(b);
        R half=upper(abs(z-w)/2),rho=upper(half/r);
        AcbPoly q;acb_poly_taylor_shift(q.v,poly.v,t.v,precision);
        R rem=0;
        C v;
        for(int i=acb_poly_length(q.v)-1;i>=1;i--){
            acb_poly_get_coeff_acb(v.v,q.v,i);
            rem=(rem+abs(v))*rho;
        }
        acb_poly_get_coeff_acb(v.v,q.v,0);
        R local=lower(abs(v)-rem);
        R cost=local>err?charge(b,half):err;
        R gap=lower(local-cost);
        if(gap>0){
            // Rotate the polynomial by a fixed unit to move real-axis vertices.
            const C rot=reverse?C(R(5)/13,R(12)/13):C(R(3)/5,R(4)/5);
            C tube=inflate(rot*v,upper(rem));
            auto jump=e2::crossing(rot*l,rot*h,tube);
            if(jump){
                jumps+=*jump;
                if(!leaves||gap<margin)margin=gap;
                peak=std::max(peak,cost);
                leaves++;
                return angle(h/l);
            }
        }
        C f=val(t);
        R lhs=edge(z,b,l,f,depth+1);
        R rhs=edge(b,w,f,h,depth+1);
        return lhs+rhs;
    }
    void count(int ell,R xmax,R height){
        C lo(R(-1)/1000),hi(xmax),b(0,height);
        C start(0,bottom);
        C a[]={lo+start,hi+start,hi+b,lo+b,lo+start};
        if(reverse)std::swap(a[1],a[3]);
        R sum=0;
        for(int j=0;j<4;j++){
            C z=a[j],w=a[j+1];
            require(v5::kernel::norm(coord(z))<1,"corner");
            int parts=reverse?3:1;
            for(int k=0;k<parts;k++){
                C p=z+(w-z)*k/parts,q=z+(w-z)*(k+1)/parts;
                sum=sum+edge(p,q,val(coord(p)),val(coord(q)),0);
            }
        }
        R turns=sum/(2*pi());
        Integer n;
        require(arb_get_unique_fmpz(n.v,turns.v),"turn ambiguity");
        require(fmpz_equal_si(n.v,jumps),"ray disagreement");
        require(jumps==(insert?(reverse?-1:1):0),"unexpected winding");
        std::cout<<"PASS "<<(reverse?"CW":"CCW")<<" "<<(insert?"injected":"physical")<<" "<<ell<<" height "<<height.str(9)<<" right "<<xmax.str(9)
                 <<" pieces "<<leaves<<" margin "<<margin.str(13)<<" error "<<peak.str(13)
                 <<" uniform "<<upper(total+err).str(13)<<" other "<<err.str(13)
                 <<" winding "<<n.str()<<" crossings "<<jumps<<"\n";
    }
};
int main(int argc,char** argv){
    try{
        Precision bits(352);
        require(argc==8,"id m top bottom height radius mode");
        int id=std::stoi(argv[1]);
        Grid g(std::stoi(argv[2]),std::stoi(argv[3]),R(argv[4]),R(argv[5]),R(argv[6]),argv[7]);
        g.count(id,R(89)/10,R(argv[5]));
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    flint_cleanup();
}

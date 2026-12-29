// Validated complex Taylor disks for q=Q/sqrt(2).
using Z=Acb;
Z pad(Z x,A e){return Z(inflate(x.re(),e),inflate(x.im(),e));}
struct Disk {
    Z r,q,v;
    A B,M;
    Disk(Z x,Z y,Z t):r(x),q(y),v(t){
        bool first=acb_is_zero(r.v);
        B=first?A(1)/4:A(1)/2;
        for(int i=0;i<20;++i){
            M=upper((abs(q)+B*abs(v)+A("0.001"))*A("1.1"));
            A g=first?A(0):B/abs(r);
            if(g+B*B*(1+g)*(1+2*M*M)/2<1)return;
            B=B/2;
        }
        throw std::domain_error("disk majorant");
    }
    Disk move(Z h,int n=64)const{
        bool first=acb_is_zero(r.v);
        Z inv=first?Z(0):Z(1)/r;
        std::vector<Z> t(n+1),sq(n);
        t[0]=q;t[1]=v;Z last;
        for(int i=0;i<n-1;++i){
            Z cub;
            for(int j=0;j<=i;++j)acb_addmul(sq[i].v,t[j].v,t[i-j].v,precision);
            for(int j=0;j<=i;++j)acb_addmul(cub.v,t[j].v,sq[i-j].v,precision);
            Z f=t[i]-2*cub;
            t[i+2]=first?f/((i+2)*(i+3)):(f+inv*last)/((i+1)*(i+2))-t[i+1]*inv;
            last=f;
        }
        Z u=t[n],d;
        for(int i=n-1;i>=0;--i){d=d*h+u;u=u*h+t[i];}
        A a=upper(abs(h)/B);
        require(a<1 && a>0,"step");
        A err=M*power(a,n+1)/(1-a);
        return Disk(r+h,pad(u,err),pad(d,err*(n+1/(1-a))/abs(h)));
    }
};
void strip(int j){
    Precision work(200);
    Disk w(0,center(),0);
    require(w.B>A(1)/8 && w.M<4,"center disk");
    A x=j<=64?A(j)/128:j<=96?A(1)/2+A(j-64)/32:A(3)/2+A(j-96)*5/64;
    A dx=j<64?A(1)/256:j<96?A(1)/64:A(5)/128;
    if(j<8)w=w.move(Z(x,A(1)/16),106);
    else{
        w=w.move(A(1)/16);
        while(w.r.re()<x){
            A step=w.B/4;
            if(w.r.re()+step>x)step=x-w.r.re();
            w=w.move(step);
        }
    }
    A y=j<8?A(35)/64:A(39)/64;
    for(int i=0;i<1000;++i){
        if(w.r.im()>y)return;
        A h=w.B/4;
        A a=sqrt(dx*dx+h*h)/w.B;
        Inner::test(a,A("0.9"),"rectangle");
        Inner::test(w.M/(1-a),A(60),"strip sup");
        Inner::test(w.M/(w.B*power(1-a,2)),A(8000),"strip derivative");
        w=w.move(Z(0,h));
    }
    throw std::domain_error("vertical range");
}

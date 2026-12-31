void local_minimum(){
 R h=num("0.0005"),j=num("286.51970"),q=h/14;
 R tail=100*powr(q,5)/(1-q),tail1=600*powr(q,5),tail2=2500*powr(q,5);
 R b0=finite("286.51970"),m=finite("286.5192")+sym(tail),p=finite("286.5202")+sym(tail);
 R n=finite("286.51945")+sym(tail/32),r=finite("286.51995")+sym(tail/32);
 R E=(p+m)/2-b0,F=(r+n)/2-b0,G=(p-m)/2,H=r-n;
 R b4=4*(E-4*F)/3,b2=E-b4,b3=4*(G-H)/3,b1=G-b3;
 R curvature=2*b2+sym(6*absR(b3)+12*absR(b4)+tail2);
 check(curvature>0&&curvature>absR(b1),"convex minimum");
 R t=sym(1);
 for(int i=0;i<4;i++){
  t=(-1*b1-3*b3*t*t-4*b4*powr(t,3)+sym(tail1))/(2*b2);
  check(absR(t)<1);
 }
 R v=b0+t*(b1+t*(b2+t*(b3+t*b4)))+sym(tail*powr(absR(t),5));
 check(absR(j+t*h-num("286.51969"))<num("4.31e-6") &&
       absR(v-num("0.83892774527081091657"))<num("2.49e-21"),"published local box");
 cout<<"local spin="<<j+t*h<<" C="<<v<<" curvature_J="<<curvature/(h*h)<<" Taylor_tail="<<tail<<endl;
 check(v<num("0.838927745270811")&&v>num("0.838927745270810"));
}

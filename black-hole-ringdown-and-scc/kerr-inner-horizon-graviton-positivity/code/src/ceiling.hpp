#pragma once
#include "vertical.hpp"
// The two helicities are distinct entries of one unit column at each j.
B ceilingG(int l,int m,B c){
 B v=sqr(c)+4*c;
 B w=c>B(2)?(v+4)/2:4*c;
 if(has0(c-2))w=(v+4)/2;
 B b=large(w,B(2*l+1)/2);
 B s=(sqr(b)+sqr(w))*(PI()/(2*b)+sqrt(l*(l+1)+w+b+B(1)/4)/sqr(b));
 return small(weight(l,m,c),s);
}

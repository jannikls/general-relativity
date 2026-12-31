#pragma once
#include <mpfr.h>
#include <cstdio>
#include <cstdarg>
#include <cfenv>
#include <cstdlib>
#include <cstring>
static void rup(){if(fesetround(FE_UPWARD))abort();}
static void rup_all(){rup();volatile double a=1,b=1e-300;if(!(a+b>1))abort();}
static int read_up(FILE* f,const char* fmt,...){
 va_list ap;va_start(ap,fmt);int n=0;
 while(*fmt){
  if(*fmt==' '){fmt++;continue;}
  int r;
  if(!strncmp(fmt,"%lf",3)){
   char s[120];r=fscanf(f,"%119s",s);fmt+=3;
   if(r==1){
    mpfr_t z;mpfr_init2(z,160);if(mpfr_set_str(z,s,10,MPFR_RNDU))abort();
    *va_arg(ap,double*)=mpfr_get_d(z,MPFR_RNDU);mpfr_clear(z);
   }
  }else if(!strncmp(fmt,"%d",2)){r=fscanf(f,"%d",va_arg(ap,int*));fmt+=2;}
  else if(!strncmp(fmt,"%s",2)){r=fscanf(f,"%s",va_arg(ap,char*));fmt+=2;}
  else abort();
  if(r!=1)break;
  n++;
 }
 va_end(ap);return n;
}

# Append isolated copies of theorems with one change to the statement.
function mark(k,x,y){src[k]=x;dst[k]=y}
BEGIN {
 if(extra){
 mark("threshold","↔ a =","↔ a ≠")
 mark("later_smaller","K < birth","K > birth")
 mark("strict_count","+1+n < v","+1+n ≤ v")
 mark("well_survives","0 < well","0 > well")
 mark("phase_derivative","-a^2*(2*r","a^2*(2*r")
 mark("outer_square","= 1+4*r","= 1-4*r")
 mark("unbounded_crossing","F n k = 0","F n k = 1")
 mark("escape","k atTop atTop","k atTop atBot")
 mark("real_metric","z.im=0","z.re=0")
 mark("uniqueness",": d=0",": d=1")
 mark("scaled_tower","m-((l:ℝ)","m+((l:ℝ)")
 mark("pole0_re","782990386/","782990382/")
 mark("edge0_rate","0.0974 <","0.14 <")
 mark("growth0","x < 1.05","x < 1.01")
 mark("turns22","n = 4","n = 3")
 }else{
 mark("denom","0 < N^2-m^2","0 < m^2-N^2")
 mark("eps2","0 < a^2-1","0 < 1-a^2")
 mark("birth_square","N^2/(N^2-m^2)","N^2/(N^2+m^2)")
 mark("birth_excess","= m^2/","= N^2/")
 mark("freq_sq","m^2*a^2/(a^2-1)","m^2*a^2/(a^2+1)")
 mark("exponents","= -v","= -s")
 mark("jacobi_diag","2*(N-1)*k","2*(N+1)*k")
 mark("throat_identity","1+d/2","1-d/2")
 mark("slope_pos","N < v","v < N")
 mark("growth_neg","2*l+1","2*l+2")
 mark("delta_square","r-1","r+1")
 mark("potential_id","well a r +","well a r -")
 mark("factor_split","-k^2*well","k^2*well")
 mark("well_pos","r < 0","r > 0")
 mark("near_disk","-1 < r","-3 < r")
 mark("well_off","0 ≤ r","r ≤ 0")
 mark("hardy_weight","1/4 +","1/4 -")
 mark("spin_gap","s ≤ l*","2*s ≤ l*")
 mark("inner_gap","2*s ≤","3*s ≤")
 mark("inner_ground","-s*(s-1)","-s*(s+1)")
 mark("trace_bound","2*a*b","3*a*b")
 mark("scalar_axis","x=0","y=0")
 mark("scalar_identity","G < 0","G > 0")
 mark("em_constant","+4*g^2","-4*g^2")
 mark("relative_winding","0.976","1.001")
 mark("integer_wind","< 1","≤ 1")
 mark("throat_counter","0.0974","0.14")
 mark("mismatch_eps_short"," < "," > ")
 mark("mismatch_eps_long"," < "," > ")
 mark("conductor_factor","+2*r^4","-2*r^4")
 }
 print "open OverExtremalKerr Real Filter Topology"
 print "namespace Mutant"
}
function flush(    i,pos) {
 if(key=="")return
 pos=index(buf,src[key])
 if(pos==0 || pos>index(buf,":=")){print "bad mutation " key >"/dev/stderr";exit 2}
 buf=substr(buf,1,pos-1) dst[key] substr(buf,pos+length(src[key]))
 sub(/^theorem /,"theorem changed_",buf)
 printf "%s",buf
 print key,first,first+sz-1 >"mutants.idx"
 first+=sz;key=""
}
FNR==1 && NR==1 {first=base+3}
/^theorem / || /^end/ {flush()}
/^theorem / {
 if(!extra && $2 ~ /^(pole|edge[0-9]|growth[0-9])/){
   if(NR%2)mark($2," < x ∧"," > x ∧")
   else mark($2,"∧ x < ","∧ x > ")
 }
 if(!extra && $2 ~ /^turns/)mark($2," : n = "," : n ≠ ")
 if($2 in src){key=$2;sz=0;buf=""}
}
key!=""{buf=buf $0 "\n";sz++}
END {flush();print "end Mutant"}

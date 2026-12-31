set -eu
awk 'BEGIN{split("teal,slate,navy",color,",");split("solid,dashed,solid",style,",");split("1.2,.95,1.5",width,",")} {x=$1*.0084;y=$2*.0084;a[1]=$3*.00968*1.1;a[2]=$4*.011;a[3]=909*(968*$3-1000*$4)*1.1e-8;for(i=1;i<=3;i++){printf "\\draw[%s,%s,line width=%spt] ",color[i],style[i],width[i]; if(NR>1)printf "(%.5f,%.5f)--",x,b[i];printf "(%.5f,%.5f)--(%.5f,%.5f);\n",x,a[i],y,a[i];b[i]=a[i]}}' ../data/verified.txt >steps.tex
for i in domain profile transmission; do
 pdflatex -halt-on-error -interaction=nonstopmode "$i.tex" > "$i.console" || { tail -25 "$i.console"; exit 1; }
 pdfinfo "$i.pdf" | grep -E 'Pages|Page size'
 pdfimages -list "$i.pdf"
 pdftotext -layout "$i.pdf" -
done

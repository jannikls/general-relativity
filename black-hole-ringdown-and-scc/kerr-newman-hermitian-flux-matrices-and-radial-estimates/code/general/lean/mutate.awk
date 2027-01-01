# Duplicate each selected theorem in its original section, with a new name.
# The clone keeps the proof. Only a single literal in the statement is changed.
BEGIN { FS="\t" }
NR==FNR { if (NF!=3 || $1 in a) exit 2; a[$1]=$2; b[$1]=$3; next }
function emit(line) { print line; n++ }
function flush(     i,l,start,changed,j,before) {
  if (name=="") return
  start=n+1; changed=0; before=1
  for(i=1;i<=m;i++){
    l=block[i]
    if(i==1) sub("theorem "name" ","theorem fault_"name" ",l)
    if(before && !changed && (j=index(l,a[name]))>0) {
      if(index(l,":=")>0 && j>index(l,":=")) exit 4
      l=substr(l,1,j-1) b[name] substr(l,j+length(a[name]))
      changed=1
    }
    if(index(l,":=")>0) before=0
    emit(l)
  }
  if(!changed) exit 3
  print name,start,n > plan
  name=""; m=0
}
{
  if($0 !~ /^ /) flush()
  if($0 ~ /^theorem /){
     split($0,words," ")
     if(words[2] in a) name=words[2]
  }
  if(name!="") block[++m]=$0
  emit($0)
}
END {flush()}

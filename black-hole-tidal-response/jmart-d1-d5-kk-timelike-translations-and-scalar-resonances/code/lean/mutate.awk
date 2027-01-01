# Attach isolated copies only. All references resolve to the original declarations.
function out(s) {print s; line++}
function flush(   pos,txt,label) {
 if (name=="") return
 pos=index(block,old[name])
 if (!pos || pos>=index(block,":= by")) {print "bad target " name > "/dev/stderr"; exit 1}
 txt=substr(block,1,pos-1) new[name] substr(block,pos+length(old[name]))
 label="mut_" name
 sub("theorem " name,"theorem " label,txt)
 sub(/\n+$/,"",txt)
 count=split(txt,parts,"\n")
 print label,line+1,line+count > "mut.idx"
 out(txt)
 line+=count-1; used++; name=""; block=""
}
NR==FNR {split($0,a,"|");old[a[1]]=a[2];new[a[1]]=a[3];wanted++;next}
/^#print|^end Soliton/ {flush();next}
{out($0)}
{source[++n]=$0}
END{
 for(i=1;i<=n;i++) {
   s=source[i]
   if(s~/^(theorem |def |--|open |set_option )/) flush()
   split(s,tok," ")
   if(tok[1]=="theorem" && tok[2] in old) name=tok[2]
   if(name!="")block=block s "\n"
 }
 flush(); out("end Soliton"); if(used!=wanted) exit 2
}

use strict;
use warnings;
use JSON::PP;
use Digest::SHA qw(sha256_hex);
sub readfile { open my $h,"<",shift or die $!; local $/; return <$h> }
sub put { my ($n,$s)=@_; open my $h,">",$n or die;print $h $s; close $h or die }
my $lean="lean";
$ENV{LEAN_PATH}=".:".$ENV{LEAN_PATH};
$|=1;
sub run {
 my ($args,$log,$fail)=@_;
 system("$lean -j2 $args >$log 2>&1");
 die "$args status $? see $log" unless $?==($fail?256:0);
 return readfile($log);
}
my $s=readfile("KerrOptics.lean");
die if $s=~/\b(?:sorry|admit|sorryAx|axiom|unsafe|native_decide)\b/;
my @names=$s=~/^theorem (\w+)\b/gm;
my %all=map {$_=>1} @names; die unless @names==142 && keys(%all)==142;
print "source SHA256 ",sha256_hex($s)," distinct=142 banned=0\n";
die if -e "KerrOptics.olean";
my $l=run("-o KerrOptics.olean KerrOptics.lean","build.log",0);die if length $l;
put("Inspect.lean","import KerrOptics\n".join("",map{"#print axioms KerrOptics.$_\n"} @names));
my $ax=run("Inspect.lean","independent-axioms.log",0);
for(split /\n/,$ax){
 /^'KerrOptics\.(\w+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)$/ or die $_;
 my ($name,$deps)=($1,$2); die unless delete $all{$name};
 for(split /, /,($deps//"")){die unless /^(?:propext|Quot\.sound|Classical\.choice)$/;}
}
die if keys %all;
print "exact axiom coverage 142. Only propext, Quot.sound, Classical.choice allowed\n";
my $a=decode_json(readfile("lean.json"))->{mutations};die unless @$a==89;
my $init="import KerrOptics\n".substr($s,index($s,'set_option'),index($s,'def poly')-index($s,'set_option'));
my $end="\nend\nend KerrOptics\n";my ($joined,$good)=($init,$init);
my @range;my %seen;my @cases;
for(@$a){
 my ($n,$old,$bad)=@{$_}{qw(name original mutant)};
 utf8::encode($old); utf8::encode($bad);
 die $n if $seen{$n}++ or index($s,$old)<0 or $bad!~/^theorem bad_\Q$n\E /;
 $old=~s/^theorem $n /theorem bad_$n / or die;
 my ($p,$q)=split /:= by/,$old,2;my ($u,$v)=split /:= by/,$bad,2;
 $u=~s/\s//g;$p=~s/\s//g;die $n unless $u ne $p && defined $q && $q eq $v;
 my $start=1+($joined=~tr/\n//);
 push @range,[$start,$start+($bad=~tr/\n//),$n];
 $joined.=$bad."\n";$good.=$old."\n";push @cases,[$n,$bad];
}
put("Positive.lean",$good.$end);run("Positive.lean","controls.log",0);
sub check {
 my ($log,@ranges)=@_;
 die $log if $log=~/unknown identifier|unexpected token|maximum recursion|maximum heartbeats|unknown tactic|failed to synthesize|type mismatch|invalid field|panic|unknown constant|missing data/i;
 my @e=$log=~/^\w+\.lean:(\d+):\d+: error/gm;
 for(@ranges){my ($a,$b,$n)=@$_;die "no rejection $n" unless grep {$_>=$a && $_<=$b} @e;}
 for(@e){my $x=$_;die "unexpected error $x" unless grep {$x>=$_->[0] && $x<=$_->[1]} @ranges}
 return join(",",@e);
}
put("Collective.lean",$joined.$end);check(run("Collective.lean","collective.log",1),@range);
print "89 same-proof controls pass, 89 collectively rejected within declarations\n";
open my $out,">","individual.log" or die;
for(@cases){
 my ($n,$bad)=@$_;my $t=$init.$bad.$end;put("Single.lean",$t);
 my $log=run("Single.lean","single.log",1);my $i=1+($init=~tr/\n//);
 my $e=check($log,[$i,$i+($bad=~tr/\n//),$n]);
 print $out "=== $n ===\n$t$log\n";
 print "$n ",sha256_hex($t)," exit=1 proof errors=$e\n";
}
print "PASS 89 separate invocations\n";

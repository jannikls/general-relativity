use strict;
use warnings;
use JSON::PP;
use Digest::SHA qw(sha256_hex);
use utf8;
use open qw(:std :encoding(UTF-8));
sub readall {open my $f,'<',shift or die; local $/; return <$f>}
my $src=readall('KerrOptics.lean');
my @names=$src=~/^theorem (\w+)/mg;
my $batch=substr($src,0,index($src,"theorem sqTwo"));
my @tests;
sub insert {
  my ($name,$before,$after)=@_;
  my $a=1+($batch=~tr/\n//);
  $after=~s/^theorem \w+/theorem bad_$name/;
  $batch.="$after\n";
  push @tests,{name=>$name,line=>$a,original=>$before,mutant=>$after};
}
for(split /\n/,$src){
  next unless /^theorem (\w+) : (.*?)=(.*?) := by ring$/;
  my ($name,$lhs,$rhs)=($1,$2,$3);
  # perturb one RHS coefficient, exponent, or sign, never the proof
  if ($rhs !~ s/(?<![A-Za-z])(\d+)/$1+1/e) {
     if ($rhs !~ s/\+/-/) { $rhs="-($rhs)" }
  }
  insert($name,$_,"theorem $name : $lhs= $rhs := by ring");
}
# Additional substantive mutations reuse the actual theorem proofs.
my @targets=(['smallImage','small','large'],['largeImage','large','small'],
 ['factor','7*','8*'],['mapFactor','(2*t)','(3*t)'],
 ['logCoefficient','240','241'],['strictInfall','0 < P','P < 0'],
 ['dimensionfulLog','240','120'],['quarticLog','192','193'],
 ['spinProduct','31','30'],['falsePositive','3/2','5/2']);
for(@targets){
 my ($n,$a,$b)=@$_;
 $src=~/^(theorem $n\b.*?)(?=^theorem |\n\n)/ms or die $n;
 my $s=$1; $s=~s/\s+$//;
 my $q=$s;
 $q=~s/^(theorem \w+ )(.*?)\Q$a\E/$1$2$b/s or die $n;
 insert($n,$s,$q);
}
$batch.="\nend\nend KerrOptics\n";
# include prior accepted declarations to satisfy the hypotheses for the targeted proofs
$batch=~s/^theorem bad_/theorem bad_/mg;
my $intro=substr($src,0,index($src,"theorem sqTwo"));
my $more=substr($src,length($intro),index($src,"-- Null-screen")-length($intro));
substr($batch,length($intro),0,$more);
my $offset=($more=~tr/\n//);
$_->{line}+=$offset for @tests;
if ($ARGV[0] eq "write") {
  open my $o,'>',"Faults.lean" or die; print $o $batch;exit;
}
my $log=readall("errors.log");
die "bad diagnostic" if $log=~/unknown identifier|unexpected token|maximum recursion|maximum heartbeats|unknown tactic|failed to synthesize|type mismatch|invalid field/i;
my @errors=$log=~/^Faults\.lean:(\d+):\d+: error/gm;
for my $i(0..$#tests){
 my $z=$tests[$i];
 my $n=($i==$#tests?100000:$tests[$i+1]{line});
 my @e=grep {$_ >= $z->{line} and $_<$n} @errors;
 die "survived $z->{name}\n" unless @e;
 $z->{errors}=\@e;
}
my $ax=readall("axioms.log");
die "invalid theorem controls" if $ax=~/sorry|warning:|error:/;
for(@names){ die "missing $_" unless $ax=~/KerrOptics\.$_\x27/; }
while ($ax=~/depends on axioms: \[([^\]]*)\]/g){
 for (split /,\s*/,$1){die "nonstandard axiom $_" unless /^(propext|Quot\.sound|Classical\.choice)$/;}
}
die unless @tests==89 && @names==142;
open my $o,'>',"lean.json" or die;
print $o JSON::PP->new->pretty->canonical->encode({version=>readall("version.log"),theorems=>scalar @names,rejected=>scalar @tests,mutations=>\@tests});
print scalar(@names)," accepted, ",scalar(@tests)," rejected\n";

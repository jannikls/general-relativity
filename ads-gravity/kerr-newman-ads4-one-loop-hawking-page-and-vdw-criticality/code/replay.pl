#!/usr/bin/env perl
# Work in a fresh directory, with a prebuilt Mathlib in LEAN_PATH.
use strict;
use warnings;
use JSON::PP;
use Digest::SHA qw(sha256_hex);
use utf8;
use open qw(:std :encoding(UTF-8));
use Encode qw(encode_utf8);
sub readfile { open my $h,"<",$_[0] or die "$!"; local $/; return scalar <$h>; }
sub writefile { open my $h,">",$_[0] or die "$!"; print $h $_[1]; close $h or die; }
my $lean = qx(lean --version);
chomp $lean;
die $lean unless $lean =~ /version 4\.37\.1, .*commit 6be762c4573d467cf3159beda61a8e74cc269a36,/;
die "wrong Mathlib revision" unless ($ENV{MATHLIB_COMMIT} // '') eq '58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf';
my $full=readfile('KNAdS4OneLoop.lean');
die if $full =~ /\b(?:sorry|admit|axiom|unsafe|native_decide|partial|implemented_by)\b/;
my @names=$full =~ /^theorem (\w+) /mg;
die "expected 203 theorem declarations" unless @names == 203;
my $queries=join "",map {"#print axioms KNAdS4OneLoop.$_\n"} @names;
writefile("Inspect.lean",$full."\n".$queries);
sub compile_file {
    my ($base)=@_;
    my $exit=system("lean -j2 -DmaxErrors=500 $base.lean > $base.log 2>&1");
    die "$base failed (process)" if $exit==-1 || ($exit&127);
    return $exit>>8;
}
die 'control failed' if compile_file("KNAdS4OneLoop");
die 'axiom check failed' if compile_file("Inspect");
my $inspection=readfile("Inspect.log");
die 'warning in control' if (readfile("KNAdS4OneLoop.log").$inspection)=~/warning:|error:/;
my %axs;
for my $name (@names) {
    $inspection =~ /'KNAdS4OneLoop\.$name' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)/ or die "missing $name\n";
    my $deps=$1 // "";
    my @ax=split /,\s*/, $deps;
    for (@ax){die "dependency $_" unless /^(?:propext|Classical\.choice|Quot\.sound)$/;}
    $axs{$name}=\@ax;
}
my ($mut)=$full =~ /\A(.*?namespace KNAdS4OneLoop\n)/s;
my @cases;
my %seen;
while ($full =~ /^-- mutate (.*?)=>([^\n]+)\n(theorem (\w+) .*?)( := by\n.*?)(?=\n\n)/msg) {
    my ($old,$new,$st,$name,$proof)=($1,$2,$3,$4,$5);
    die "invalid mutation $name" if $seen{$name}++ || !exists $axs{$name} || $old eq $new;
    my $pos=rindex($st,$old);
    die "$name missing $old" if $pos<0;
    substr($st,$pos,length $old)=$new;
    my $start=1+($mut=~tr/\n//);
    $mut.=$st.$proof."\n\n";
    my $end=($mut=~tr/\n//);
    push @cases,{name=>$name,old=>$old,new=>$new,first=>$start,last=>$end,errors=>[]};
}
$mut.="end KNAdS4OneLoop\n";
die "expected 117 distinct mutations" unless @cases == 117;
writefile("Mutants.lean",$mut);
die 'mutant exit' unless compile_file('Mutants')==1;
my $log=readfile("Mutants.log");
die "non-proof diagnostic" if $log=~/unknown identifier|unexpected token|maximum number|timeout|ambiguous|unterminated|type mismatch|failed to synthesize|invalid field|unknown constant|parser error/i;
while ($log=~/^Mutants\.lean:(\d+):(\d+): error: (.*)$/mg) {
    my ($ln,$col,$msg)=($1,$2,$3);
    my @in=grep {$_->{first}<=$ln && $ln<=$_->{last}} @cases;
    die "outside mutant at $ln" unless @in==1;
    die "diagnostic $ln $msg" unless $msg=~/^(?:unsolved goals|linarith failed to find a contradiction)$/;
    push @{$in[0]{errors}},[$ln,$col,$msg];
}
for (@cases) { die "survivor $_->{name}\n" unless @{$_->{errors}} == 1; }
my $nt=scalar @names;
my $nm=scalar @cases;
die if $nt!=scalar(keys %axs);
my $data={version=>$lean,mathlib_commit=>$ENV{MATHLIB_COMMIT},control_exit=>0,axioms=>\%axs,
    control_sha256=>sha256_hex(encode_utf8($full)),count=>$nt,mutated_sha256=>sha256_hex(encode_utf8($mut)),
    negative_exit=>1,mutants=>\@cases,rejected=>$nm};
writefile("lean.json",JSON::PP->new->pretty->canonical->encode($data));
print "$nt checked, $nm rejected\n";

# Twelve additional challenges, disjoint from the archived mutations.
# For four inequality proofs use norm_num to avoid a tactic application error.
my @extra=(
 [qw(hp_spin_constant 212/45 211/45)],
 [qw(hp_temperature 1/(1+u^2) 2/(1+u^2))],
 [qw(kp_point_ext 5+3 5+4)],
 [qw(ct_constraint c-6*b c-5*b)],
 [qw(eh_implicit -7/9 7/9)],
 [qw(rn_measured_down <3/8 >3/8 1)],
 [qw(kerr_bracket 218783 218781)],
 [qw(quartic_coefficient s^2/g s^3/g)],
 [qw(running_ratio 6*V 5*V)],
 [qw(charged_TL d<0 d>0 1)],
 [qw(coexistence_sign >0 <0 1)],
 [qw(hp_measured_down <0 >0 1)]
);
my ($fresh)=$full =~ /\A(.*?namespace KNAdS4OneLoop\n)/s;
my %span;
die unless @extra==12;
for (@extra) {
    my ($n,$a,$b,$short)=@$_;
    die $n if $seen{$n}++ or !exists $axs{$n};
    my ($st,$proof)=$full =~ /^(theorem \Q$n\E .*?)( := by\n.*?)(?=\n\n)/ms;
    my $pos=rindex($st,$a);
    die $n if $pos<0;
    substr($st,$pos,length $a)=$b;
    $proof=" := by\n  norm_num" if $short;
    my $start=1+($fresh=~tr/\n//);
    $fresh.=$st.$proof."\n\n";
    $span{$_}=$n for $start..($fresh=~tr/\n//)-1;
}
writefile('Extra.lean',$fresh."end KNAdS4OneLoop\n");
die 'negative control exit' unless compile_file('Extra')==1;
my $err=readfile('Extra.log');
my %failed;
for (split /\n/,$err) {
    next unless /error:/;
    die $_ unless /^Extra\.lean:(\d+):\d+: error: (?:unsolved goals|linarith failed to find a contradiction)$/;
    die $_ unless exists $span{$1} && !$failed{$span{$1}}++;
}
die $err unless keys(%failed)==12;
print "12 additional rejections verified\n";

use strict;
use warnings;
sub loadtext {my $f=shift; open my $h,"<",$f or die "$f: $!";local $/;return <$h>}
my $src=loadtext("Certificate.lean");
my $bl=loadtext("Baseline.lean");
my $mu=loadtext("Mutations.lean");
my $ax=loadtext("baseline.log");
my @decl=$src=~/^theorem (\w+)/gm;
my %names=map {$_=>1} @decl;
die 'inventory' unless keys(%names)==117 && @decl==117;
die 'baseline altered' unless $bl eq $src.join('',map {"#print axioms Cert.$_\n"} @decl);
die 'unsafe' if $src=~/\b(?:sorry|admit|axiom|unsafe|implemented_by|native_decide|run_tac)\b/;
for my $name (@decl) {
    die "signature $name" unless $ax=~/^'Cert\.\Q$name\E' (?:depends on axioms: \[(?:propext|Classical\.choice|Quot\.sound)(?:, (?:propext|Classical\.choice|Quot\.sound))*\]|does not depend on any axioms)$/m;
}
print "PASS named obligations, printed axiom whitelist 117/117\n";
my @lines=split /\n/,$mu;
my $err=loadtext('mutations.log');
my @fail=$err=~/^Mutations.lean:(\d+):\d+: error:/gm;
my %seen;my $cnt=0;
for my $map(split /\n/,loadtext('map.log')) {
    $map=~/^(\d+) (\d+) (\w+) (.+) => (.+)$/ or die $map;
    my ($start,$end,$name,$from,$to)=($1,$2,$3,$4,$5);
    my ($o)=$src=~/^(theorem \Q$name\E\b.*?)(?:\n\n)/ms;
    my $change=join("\n",@lines[$start-1..$end-1]);
    die "edit $map" if $seen{$name}++ or !defined $o or index($o,$from)<0 or index($o,$from)>index($o,':= by');
    die "removed baseline $name" if index($mu,$o)<0;
    $o=~s/^theorem /theorem mutant_/;
    $o=~s/\Q$from\E/$to/;
    die "difference $map" unless $change eq $o;
    my @errors=grep {$_ >= $start and $_ <= $end} @fail;
    die "uncovered $name" unless @errors;
    print "$name => rejected at @errors\n";$cnt+=@errors;
}
die 'missing mutants' unless keys(%seen)==40 and $cnt==41 and @fail==41;
print "PASS 40 single edits to statements, unchanged proofs, 41 mapped errors\n";
my @common=$ax=~/^'Cert\.\w+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$/gm;
die 'dependency split' unless @common==116 && $ax=~/^'Cert\.inverse_p_recursion' depends on axioms: \[propext, Quot\.sound\]$/m;
print "PASS dependencies 116 triples, inverse_p_recursion pair\n";

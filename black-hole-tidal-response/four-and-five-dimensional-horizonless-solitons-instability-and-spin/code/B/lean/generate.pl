use strict;
use warnings;
# Each copy is an isolated theorem referring only to certified imports.
my (%body,%seen);
open my $ax,'>',"Audit.lean" or die $!;
print $ax "import GRS\n";
for my $unit (qw(MB Families Bubble Orbit Lift Refine Bridge Maps Fields GRS)) {
  open my $in,'<',"$unit.lean" or die $!;
  my $src=do { local $/; <$in> };
  while ($src =~ /^(theorem (\w+)\b.*?)(?=\n\n|\nend |\z)/gms) {
    $body{"$unit.$2"}=$1;
    print $ax "#print axioms $unit.$2\n";
  }
}
close $ax;
open my $map,'>',"ranges.tsv" or die $!;
for my $mode (qw(Control Mutated)) {
  open my $out,'>',"$mode.lean" or die $!;
  open my $spec,'<',"changes.tsv" or die $!;
  my $s="import GRS\nopen Real Filter Topology\n";
  while (<$spec>) {
    chomp;
    my ($unit,$name,$from,$to)=split /\t/;
    my $k="$unit.$name";
    my $p=$body{$k} // die "missing $k";
    my ($stmt,$proof)=split /:= by/,$p,2;
    die $k unless defined $proof && $from ne $to;
    $stmt =~ s/theorem $name/theorem test_$name/;
    if ($mode eq 'Mutated') {
      die "duplicate $k" if $seen{$k}++;
      $stmt =~ s/\Q$from\E/$to/ or die "missing token $k";
    }
    $s.="namespace $unit\n";
    my $lo=1+($s =~ tr/\n//);
    $s.="$stmt:= by$proof\n";
    my $hi=($s =~ tr/\n//);
    print $map "$k\t$lo\t$hi\n" if $mode eq 'Mutated';
    $s.="end $unit\n\n";
  }
  print $out $s;
  close $out;
}

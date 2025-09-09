#!/usr/bin/perl
use lib $ENV{'SCRIPTS'};
use Getopt::Std;
use strict;
use ENV;

$| = 1;

my $opts = {};
&getopts('D:u:p:i:', $opts);

my $dbh = &connect($opts);

open(my $in, $opts->{'i'});
open(OUT, $opts->{'i'} . ".converted");
my $header = <$in>;
print $header;

my $q = "SELECT distinct f2.accession FROM feature_accessions f1, feature_accessions f2"
    . " WHERE f1.accession = ? AND f2.feature_id=f1.feature_id AND f2.source=\"locus_tag\"";
my $sth = $dbh->prepare($q);

while (my $line = <$in>) {
    chomp $line;
    my @accs = split(/\t/, $line);
    my @new = @accs[0..11];
    foreach my $a (@accs[12..$#accs]) {
	if (!$a) { push @new, ""; next }
	$sth->execute($a);
	my @r = $sth->fetchrow_array;
	if (@r) { push @new, $r[0] }
	else { push @new, $a }
    }
    print join("\t", @new) . "\n";
}

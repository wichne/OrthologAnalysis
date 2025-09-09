#!/usr/bin/perl

use DBI;
use Bio::SeqIO;
use Bio::Seq;
#use Getopt::Std;
use Data::Dumper;
use strict;
use lib "/share/scripts/";
use ENV;
use vars qw ($dbh %FEAT_NAME);

my $args = {};
#&getopts('i:F:', $args);

#my $filename = $args->{'i'} or die "Need to provide filename with -i\n";
#my $format = $args->{'F'} ? $args->{'F'} : undef;
while (my $filename = <STDIN>) {
    my $outfile = $filename;
    $outfile =~ s/\.\w+$/\.info/;
    open my $out, ">$outfile";
    select $out;
    my $in = Bio::SeqIO->new(-file => $filename);
#,
#			 -format => $format);
    while (my $seqo = $in->next_seq) {
	my @features = $seqo->get_SeqFeatures();
	# the first feature in a genbank file is the sequence itself
	# we need to insert the sequence into assembly, stan and asmbl_data
	my $seqObj = shift @features;
	
	my $seq_id = $seqObj->seq_id;
	if (! defined $seq_id) { warn "No seq_id found in object"; next;}
	
	my ($start, $strand, $locus_tag);
	foreach my $featObj (@features) {
	    if ($featObj->primary_tag eq "CDS") {
		if ($featObj->has_tag('locus_tag')) {
		    $locus_tag = [$featObj->get_tag_values('locus_tag')]->[0];
		    $start = $featObj->strand == -1 ? $featObj->end : $featObj->start;
		    $strand = $featObj->strand < 0 ? "-" : "+";
		    print "$locus_tag\t$start\t$strand\t$seq_id\n";
		}
		next;
	    }
	}
    }
}

exit();


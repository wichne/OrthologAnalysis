#!/usr/bin/perl
use strict;

my $length_cutoff = 0.7;
my $id_cutoff = 30;
my $VERBOSE = 1;

my $OFout_dir = $ARGV[0];
my $HITS = {};
for my $file (<*.txt.gz>) {
    # Read in all the hits that beat pre-set cutoffs of %id and length.
    print "Reading file $file\n";
    
    open (IN, "zcat $file |") or die "Can't open file $file: $!\n";

    while (my $line = <IN>) {
	chomp $line;
	#qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
	my @f = split(/\t/, $line);
	if (@f != 12) { die "Bad format.\n$line";}
	my ($qry, $trg, $perid, $length, $mm, $gap, $qstart, $qend, $sstart,
	    $send, $evalue, $bits) = @f;
	if ($qry eq $trg) {
	    # this is the self-hit file - shall we skip it?
	    $HITS->{$qry}->{self_hit} = $bits;
	} else {
	    my ($trgdb, $trgidx) = split("_", $trg);
	    # store only the top hit for each protein
	    # (but what if secondary hits have equivalent scores?)
	    # if (defined $HITS->{$qry}->{$trgdb} && $bits == $HITS->{$qry}->{$trgdb}->{'bits'}) {
	    # print "$qry has multiple equivalent hits. Not using.";
	    # delete $HITS->{$qry}; # but this doesn't prevent subsequent population.
	    # }
	    if (! defined $HITS->{$qry}->{$trgdb} &&
		$perid >= $id_cutoff && (($qend-$qstart+1)/$length) > $length_cutoff) {
		$HITS->{$qry}->{$trgdb} = {'tophit' => $trg,
					       'per_id' => $perid,
					       'bits' => $bits,
					       'data' => $line};
	    }
	}
    }
    close IN;
}

my %BBH;
my $AAI = {};
# this is looking for RBH
for my $qry (keys %$HITS) {
    my ($qrydb, $qryidx) = split("_", $qry);
    for my $trgdb (keys %{$HITS->{$qry}}) {
	if (! defined $HITS->{$qry}->{$trgdb}) {
	    print "$qry, $trgdb\n";
	    exit();
	}
	my $this = $HITS->{$qry}->{$trgdb}->{'tophit'};
	# This is where we test for reciprocity
	if (defined $HITS->{$this}->{$qrydb} &&
	    $HITS->{$this}->{$qrydb}->{'tophit'} eq $qry) {
	    # store the RBH relationship
	    $BBH{$qry}->{$trgdb} = $this;
	    $BBH{$this}->{$qrydb} = $qry;

	    # store the %id for AAI analysis
	    push @{$AAI->{$qrydb}->{$trgdb}}, $HITS->{$qry}->{$trgdb}->{'per_id'};
	    push @{$AAI->{$trgdb}->{$qrydb}}, $HITS->{$this}->{$qrydb}->{'per_id'};
	}
    }
}
	
my @DB = sort keys %$AAI;
for (my $i=0; $i<@DB; $i++) {
    my $db1 = $DB[$i];
    print STDERR "Doing $db1...\n";
    for (my $j=$i+1; $j<@DB; $j++) {
	my $db2 = $DB[$j];
	print STDERR "...with $db2\n";
	if (! defined $AAI->{$db1}->{$db2}) { next } # If we don't have scores for these two dbs

	# Calculate the AAI for the two genomes so we can set a threshhold.
	my $index = scalar(@{$AAI->{$db1}->{$db2}}); # how many bbhs are there?
	my $sum = 0;
	foreach (@{$AAI->{$db1}->{$db2}}) { $sum += $_ } # sum the AAIDs
	my $avg = $sum/$index; # calculate the average

	# Calculate the stdev for bbh AAI
	my $x = 0;
	foreach (@{$AAI->{$db1}->{$db2}}) { $x += ($_ - $avg)**2 }
	my $stdev = sqrt($x/$index);

	# The threshhold is 2 stdev from the average.
	my $keep_threshold = sprintf "%.2f\n",($avg-2*$stdev);
	if ($keep_threshold < $id_cutoff) { $keep_threshold = $id_cutoff }
	
	if ($VERBOSE) {
	    print "$db1 - $db2\n";
	    print "index =    $index\n";
	    printf "Avg per_id = %.2f\n",$avg;
	    printf "St dev     = %.2f\n",$stdev;
	    print "Keep threshold  = $keep_threshold\n";
	}
	
	open OUT, ">BBH/${db1}_BBH_${db2}";	
	# we want to print out because this is the multiparanoid input
	# OID     bits    'species'               'IPscore'  gene        boostrap
	# 1       1302    dros_sh_dfl_12.pep      1.000   S0_Dshi_0002    100%
	# 1       1302    bin05.pep       1.000   bin05_02438     100%

	# some of it we'll make up (like IPscore and bootstrap)

	my $n = 0;
	foreach my $p (sort {$a cmp $b} keys %BBH) {
	    my ($pdb, $pidx) = split("_", $p);
	    if ($pdb ne $db1) { next }
	    if (defined $BBH{$p}->{$db2} &&
		$HITS->{$p}->{$db2}->{'per_id'} >= $keep_threshold) {
		$n++;

		# multiParanoid input
		print OUT "$n\t$HITS->{$p}->{$db2}->{bits}\t$db1\t$HITS->{$p}->{$db2}->{score}\t$p\t100%\n";
		print OUT "$n\t$HITS->{$BBH{$p}->{$db2}}->{$db1}->{bits}\t$db2\t$HITS->{$BBH{$p}->{$db2}}->{$db1}->{score}\t$BBH{$p}->{$db2}\t100%\n";

	    }
	}
	close OUT;
    }
}

exit();

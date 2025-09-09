#!/usr/bin/perl
#This is a script that makes output from the intermediate results files of the pipeline
use strict;
use Getopt::Long;
use lib $ENV{ORTHO};
use OrthologAnalysis;

$| = 1;

our (@dbs, $prefix, %DONE);
my $bbhfile = "multiparanoid.out";
my $cluster_file = "geneFamily";
my $synfile = "synteny_ortho.out";
my $equiv_file = "all.equivalog.tblout";
my $nameglob = "gff";
my $path = ".";
my $faext = "faa";
my $OrthoFinder_file = "Orthogroups.tsv";

&GetOptions(
    "namebase=s" => \$prefix,
    "bbh=s" => \$bbhfile,
    "syn=s" => \$synfile,
    "mcl=s" => \$cluster_file,
    "hmm=s" => \$equiv_file,
    "orthf=s" => \$OrthoFinder_file,
    "glob=s" => \$nameglob,
    "path=s" => \$path,
    "faext=s" => \$faext,
    );

for my $f (glob("$path/input/*.$nameglob")) { $f =~ /$path\/input\/(.*)\.$nameglob$/; push @dbs, $1 }
if (! @dbs) { die "Need to have a $nameglob file for each genome\n" }
#$prefix or die "Please provide an orthlog family prefix with --namebase\n";
#$bbhfile or die "Please provide multiparanoid.out file with --bbh";
#$synfile or die "Please provide synortho.out with -syn";
#$cluster_file or die "Please provide out.mcl.all.I40 with --mcl";

# first we need to link all the protein identifiers with their databases
# go through each dataset and build PtoDB
my ($PtoDB, $DBtoP, $PtoANN) = &parse_gff_files("$path/input", $nameglob);

print STDERR "Parsing BBH from '$bbhfile'...\n";
my ($PtoB, $BtoP) = &read_BBH("$bbhfile") if ($bbhfile);

my ($PtoS, $StoP);
if ($synfile) {
    print STDERR "Parsing synteny from '$synfile'...\n";
    ($PtoS, $StoP) = &read_SYN("$synfile");
}

print STDERR "Parsing MCL clusters from '$cluster_file'...\n";
my ($PtoM, $MtoP) = &read_MCL("$cluster_file") if ($cluster_file);

my($PtoO, $OtoP);
if ($OrthoFinder_file) {
    print STDERR "Parsing OrthoFinder clusters from '$OrthoFinder_file'...\n";
    ($PtoO, $OtoP) = &read_OrthoFinder("$OrthoFinder_file") if ($OrthoFinder_file);
}

my ($PtoH, $HtoP);
if ($equiv_file) {
    print STDERR "Parsing equivalogs from '$path/output/$equiv_file'...\n";
    ($PtoH, $HtoP) = &read_HMM("$path/output/$equiv_file");
}

# go through each dataset
my $SCORE = {};
my %prots;
foreach my $db (@dbs) {
    if ($db eq "all") { next }
    my $filepath;
    if (-e "$path/input/$db.$nameglob") {
		$filepath = "$path/input/$db.$nameglob";
    }
    foreach my $acc (sort {$a cmp $b} @{$DBtoP->{$db}}) {

	my $id = $db . "__" . $acc;
	$prots{$id}++; # this is for building the matrix later
	
	if (defined ($PtoM->{$acc})) {
	    my $fam = $PtoM->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($MtoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$MtoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 1;
		    }
		}
		if ($d eq $db) { last }
	    }
	}

	if (defined ($PtoM->{$acc})) {
	    my $fam = $PtoM->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($MtoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$MtoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 1;
		    }
		}
		if ($d eq $db) { last }
	    }
	}

	if (defined ($PtoO->{$acc})) {
	    my $fam = $PtoO->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($OtoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$OtoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 2;
		    }
		}
		if ($d eq $db) { last }
	    }
	}

	if (defined ($PtoB->{$acc})) {
	    my $fam = $PtoB->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($BtoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$BtoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 4;
		    }
		}
		if ($d eq $db) { last }
	    }
	}

	if (defined ($PtoH->{$acc})) {
	    my $fam = $PtoH->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($HtoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$HtoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 8;
		    }
		}
		if ($d eq $db) { last }
	    }
	}

	if (defined ($PtoS->{$acc})) {
	    my $fam = $PtoS->{$acc};
	    foreach my $d (reverse(@dbs)) {
		if (defined ($StoP->{$fam}->{$d})) {
		    foreach my $pacc (@{$StoP->{$fam}->{$d}}) {
			my $pid = $d . "__" . $pacc;
			$SCORE->{$id}->{$pid} += 16;
		    }
		}
		if ($d eq $db) { last }
	    }
	}
    }
}
		    
# Instantiate output file
open(my $OUT, ">$prefix.tsv") or die "Can't open $prefix.tsv for write: $!\n";
print $OUT "GeneID";
foreach my $p(sort keys %$SCORE) {
    foreach my $q (sort keys (%{$SCORE->{$p}})) {
	printf $OUT "$p\t$q\t%.03f\n", (1 - ($SCORE->{$p}->{q}/31));
    }
}


#print $OUT "\n";

#foreach my $p(sort keys %prots) {
#    print $OUT "$p";
#    foreach my $q(sort keys %prots) {
#	print $OUT "\t";
#	if (defined $SCORE->{$p}->{$q}) { printf $OUT "%.03f", $SCORE->{$p}->{$q}/31 }
#	else { print $OUT "0" }
#    }
#    print $OUT "\n";
#}

exit();

sub read_BBH {
    my $infile = shift;
    # open file
    open my $in, $infile or die "Can't open '$infile': $!\n";

    # first line is header
    my $line = <$in>;

    # read in rest of input file of ortholog families
    # P[rotein]toO[rthofam], O[rthofam]toP[rotein]
    our (%PtoB, %BtoP);
    while ($line = <$in>) {
	chomp $line;
	my $parafam;
	my ($orthofam, $db, $locus, $seed, $conf, $all_db, $tree_conflict) = split/\t/, $line;
	my $acc = id_from_accession($locus);
	if (defined $PtoB{$acc}) { 
		warn "BBH: $orthofam: protein $acc has already been assigned to $PtoB{$acc}\n";
		next; 
	}
	if (defined ($BtoP{$orthofam}->{$db})) {
	    warn "BBH: $orthofam: $db already contributes (" . join(" ", @{$BtoP{$orthofam}->{$db}}) . "); adding $acc.\n";
	}
	push @{$BtoP{$orthofam}->{$db}}, $acc;
	$PtoB{$acc} = $orthofam;
    }
    return(\%PtoB, \%BtoP);
}

sub read_SYN {
    my $infile = shift;
    open my $in, $infile or die "Can't open $infile for read: $!\n";
    # first line defines columns
    chomp(my $header = <$in>);
    my @db = split/\t/, $header;
    #shift @db; # get rid of first element which is just 'Id'
    
    my %PtoS;
    my %StoP;
    while (my $line = <$in>) {
	chomp $line;
	my @dg = split/\t/, $line;
	my $famid = $dg[0];
	for (my $i=1;$i<@dg;$i++) {
	    if (! $dg[$i]) { next }
	    my $acc = id_from_accession($dg[$i]);
		if (defined $PtoS{$acc}) { 
			warn "SYN: $famid: protein $acc has already been assigned to $PtoS{$acc}\n";
			next; 
		}
	    push @{$StoP{$famid}->{$db[$i]}}, $acc;
	    $PtoS{$acc} = $famid;
	}
    }
    return (\%PtoS, \%StoP);
}

sub read_MCL {
    my $infile = shift;

    # read in clusters for superfamily names
    open my $in, $infile or die "Can't open $infile for read: $!\n";
    my %PtoC;
    my %CtoP;
    my $i = 0;
    while (my $line = <$in>) {
	$i++;
	chomp $line;
	my @f = split /\t/, $line;
	foreach my $f(@f) {
	    my $acc = id_from_accession($f);
		if (defined $PtoC{$acc}) { 
			warn "MCL: $i: protein $acc has already been assigned to $PtoC{$acc}\n";
			next; 
		}
	    push @{$CtoP{$i}->{$PtoDB->{$acc}}}, $acc if (defined $PtoDB->{$acc});
	    $PtoC{$acc} = $i; # link cluster id to gene
	}
    }
    return \%PtoC, \%CtoP;
}

sub read_OrthoFinder {
    my $infile = shift;

    # read in the clusters
    open my $in, $infile or die "Can't open $infile for read: $!\n";
    my %PtoOF;
    my %OFtoP;
    my $i = 0;
    while (my $line = <$in>) {
	$i++;
	chomp $line;
	my @f = split(/\t/, $line);
	my $OG = shift(@f);
	foreach my $f(@f) {
	    my @a = split(/,/, $f);
	    foreach my $id(@a) {
		my $acc = id_from_accession($f);
		if (defined $PtoOF{$acc}) {
		    warn "OrthoFinder: $OG: protein $acc has already been assigned to $PtoOF{$acc}\n";
		    next;
		}
		push @{$OFtoP{$OG}->{$PtoDB->{$acc}}}, $acc if (defined $PtoDB->{$acc});
		$PtoOF{$acc} = $OG;
	    }
	}
    }
    return \%PtoOF, \%OFtoP;
}

sub read_HMM {
    my $infile = shift;
    open my $in, $infile or die "Can't open HMM file $infile: $!\n";
    my %PtoH;
    my %HtoP;
    while (my $line = <$in>) {
		next if ($line =~ /^#/);
		chomp $line;
		my @f = split(/\s+/, $line, 19);
		my $hmm_acc = $f[3];
		my $acc = id_from_accession($f[0]);
		if (defined $PtoH{$acc}) { 
			warn "HMM: $hmm_acc: protein $acc has already been assigned to $PtoH{$acc}\n";
			next;
		}
		$PtoH{$acc} = $hmm_acc;
		push @{$HtoP{$hmm_acc}->{$PtoDB->{$acc}}}, $acc if $PtoDB->{$acc};
    }
    return (\%PtoH, \%HtoP);	    
}

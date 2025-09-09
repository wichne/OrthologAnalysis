###### FIRST SCREEN - EQUIVALOGS
# take this data as is and print it out
foreach my $acc (keys %$HtoP) {
	my (%this, %genes, %thisfam, %ann, $gcount, $ocount);
	foreach my $d (keys %{$HtoP->{$acc}}) {
		if ( @{$HtoP->{$acc}->{$d}} > 0) {
			$gcount++;
			foreach my $p (@{$HtoP->{$acc}->{$d}}) {
				$this{hmmfam}->{$acc}++;
				# determine if any other families apply by counting them up here and looking for complete coverage later
				if (defined ($PtoB->{$p})) { $this{bbhfam}->{$PtoB->{$p}}++; }
				if (defined ($PtoM->{$p})) { $this{mclfam}->{$PtoM->{$p}}++; }
				if (defined ($PtoS->{$p})) { $this{synfam}->{$PtoS->{$p}}++; }
				if (defined ($PtoOF->{$p})) { $this{ortfam}->{$PtoOF->{$p}}++; }
				if (defined ($PtoMM->{$p})) { $this{mmfam}->{$PtoMM->{$p}}++; }

				# grab the gene and mark it done
				push @{$genes{$d}}, $p;
				$ocount++;
				if (! %ann ||
					$ann{'product'} =~ /^\#/ ||
					$ann{'product'} =~ /hypothetical protein/ ||
					$ann{'product'} =~ /^\s*bin\=[^;]+;\s*$/) {
					%ann = %{$PtoANN->{$p}};
				}
				$DB{$d}->{'out'}++;
				$DONE{$p} = 1;
			}
		}
	}
	# now look to see if any of the other families apply
	# ie every member of the orthogroup is a member
	# okay, I'm actually using 2/3 of group being a member as a cutoff
	foreach my $type (keys %this) {
		foreach my $fam (keys %{$this{$type}}) {
			if ($this{$type}->{$fam} >= (0.67 * scalar(keys(%genes)))) {
				$thisfam{$type} = $fam;
			}
		}
	}

	# print out
	print_row($gcount, $ocount, \%thisfam, \%ann, \%genes);
}

##### SECOND SCREEN - protein clustering memberships
# go through each dataset
foreach my $db (@dbs) {
    if ($db eq "all") { next }
    print STDERR "Finding orthologs for $db...\n";
	print $logh "Doing $db ->\n";
    my $filepath;
    if (-e "$path/input/$db.$nameglob") {
		$filepath = "$path/input/$db.$nameglob";
    }

    # to optimize analysis, we will first go through all the genes in a genome and count up how much
    # orthology evidence each gene has. 
	# 2023-05-03 have removed HMM and synteny from this part (as HMM is dealt with above and syneteny,
	# well, not working without BBH evidence)
    my ($with_MCL, $with_HMM, $with_BBH, $with_SYN, $with_OG, $with_MM);
    my %ORTHEV;
	if (! $DBtoP->{$db}) { die "Why db $db not in DBtoP structure?\n"}
    foreach my $acc (sort {$a cmp $b} @{$DBtoP->{$db}}) {
		$ORTHEV{$acc} = 0;
		$DB{$db}->{in}++;

		# count up the ortholog evidences applying weights that will sum to unique values
		if (defined ($PtoM->{$acc}))  { $ORTHEV{$acc} += 1; $with_MCL++; }
		if (defined ($PtoOF->{$acc})) { $ORTHEV{$acc} += 2; $with_OG++; }
		if (defined ($PtoMM->{$acc})) { $ORTHEV{$acc} += 4; $with_MM++; }
		if (defined ($PtoB->{$acc}))  { $ORTHEV{$acc} += 8; $with_BBH++; }
		if (defined ($PtoH->{$acc}))  { $ORTHEV{$acc} += 10; $with_HMM++; }
		if (defined ($PtoS->{$acc}))  { $ORTHEV{$acc} += 1; $with_SYN++; }

    }

    print $logh $DB{$db}->{'in'} . " proteins found\n"
		. "with MCL: $with_MCL\n"
		. "with OrthoFinder: $with_OG\n"
		. "with BBH: $with_BBH\n"
		. "with mmseqs2: $with_MM\n"
		. "with HMM: $with_HMM\n"
		. "with SYN: $with_SYN\n";

	# Now we will go through all the genes in order of decreasing
    # evidence, marking 'DONE' genes that get assigned to families
    for my $acc (sort {$ORTHEV{$b} <=> $ORTHEV{$a} || $a cmp $b } keys %ORTHEV) {
		# pull the annotation
		if (! $acc) { warn "Blank accession?"}
		if ($DONE{$acc}) { next } # need this here, too to avoid double-printing
		
		my $orth_annotation = $PtoANN->{$acc};
		# pull the ortholog information
		my ($bbhfam, $mclfam, $synfam, $hmmfam, $og, $mm);
		if (defined ($PtoB->{$acc})) { $bbhfam = $PtoB->{$acc}; }
		if (defined ($PtoM->{$acc})) { $mclfam = $PtoM->{$acc}; }
		if (defined ($PtoH->{$acc})) { $hmmfam = $PtoH->{$acc}; }
		if (defined ($PtoS->{$acc})) { $synfam = $PtoS->{$acc}; }
		if (defined ($PtoOF->{$acc})) { $og   = $PtoOF->{$acc}; }
		if (defined ($PtoMM->{$acc})) { $mm   = $PtoMM->{$acc}; }
		
		# GenomeCount - number of genomes with an ortholog
		# must be at least 1
		my $gcount = 0;
		my $ocount = 0;
		my %genes; # holds the genes for the ortholog family
		
		print $logh "looking for orthologs to $acc (score = $ORTHEV{$acc})\n";
		# in this version, we will score potential orthologs based on their family membership
		if (defined $ORTHEV{$acc}) {
			my %POT_ORTH;
			# sum up evidence for each member of each ev-type
			foreach my $d (@dbs) {
				# start with the least restrictive: mcl
				foreach my $pacc (@{$MtoP->{$mclfam}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 1 unless ($DONE{$pacc}); # a low weight for the non-specific assignment
				}
				
				# the OrthoFinder is more specific
				foreach my $pacc (@{$OFtoP->{$og}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 2 unless ($DONE{$pacc});
				}
				
				# now the bbh fam
				foreach my $pacc (@{$BtoP->{$bbhfam}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 8 unless ($DONE{$pacc});
				}
				
				# now the mmseqs2 fam
				foreach my $pacc (@{$MMtoP->{$mm}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 4 unless ($DONE{$pacc});
				}
				
				# now the hmm fam
				foreach my $pacc (@{$HtoP->{$hmmfam}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 4 unless ($DONE{$pacc});
				}
				
				# now the syn fam
				foreach my $pacc (@{$StoP->{$synfam}->{$d}}) {
					$POT_ORTH{$d}->{$pacc} += 8 unless ($DONE{$pacc});
				}
			}
			# now go through the potentials and get the best ones. If there's a tie, print them both
			foreach my $d (@dbs) {
				#print $logh "\tall potentials for $d: " . join(",", keys(%{$POT_ORTH{$d}})) . "\n";
				my @best = &get_best($POT_ORTH{$d}, $ORTHEV{$acc});
				if (@best) {
					my @ids;
					foreach my $bacc(@best) {
						if ($DONE{$bacc}) { next }
						print $logh "\tfound BEST $d|$bacc ($POT_ORTH{$d}->{$bacc})\n";
						push @ids, $bacc;
						if (! $orth_annotation ||
							$orth_annotation->{'product'} =~ /^\#/ ||
							$orth_annotation->{'product'} =~ /hypothetical protein/ ||
							$orth_annotation->{'product'} =~ /^\s*bin\=[^;]+;\s*$/) {
							$orth_annotation = $PtoANN->{$bacc};
						}
						$DB{$PtoDB->{$bacc}}->{'out'}++;
					}
					$genes{$d} = \@ids;
					$DONE{$_} = 1 foreach (@ids);
					$gcount ++;
					$ocount += scalar(@best);
				} else {
					$genes{$d} = [];
				}
	    	}
		} else { die "!!! How does $acc (" . $PtoDB->{$acc} . ") not have an ORTHEV entry?\n"; }
	
#		if ($gcount > 0 && ! grep($acc, $genes{$db})) {
#			die("Hmm. The family for $acc didn't include $acc. $hmmfam, mcl $mclfam, bbh $bbhfam, syn $synfam.\n");
#		} els
		if ($gcount == 0) { # if there are no orthologs, make a singleton
			$genes{$db} = [$acc]; #$PtoANN->{$acc}->{'locus_tag'};
			$DONE{$acc} = 1;
			$DB{$db}->{'out'}++;
			$gcount++;
			$ocount++;
		}
	
		#$product =~ s/\"//g;
		print_row($gcount, $ocount, {'mclfam'=>$mclfam,
									 'og' => $og,
									 'bbhfam' => $bbhfam,
									 'mm' => $mm,
									 'synfam' => $synfam,
									 'hmmfam' => $hmmfam,
									}, $orth_annotation, \%genes);
#		print $OUT join("\t",(
#					$mclfam,
#					$og,
#					$bbhfam,
#					$mm,
#					$synfam,
#					$hmmfam,
#					$gcount,
#					$ocount,
#					$orth_annotation->{'product'},
#					$orth_annotation->{'gene'},
#					$orth_annotation->{'role'},
#					$orth_annotation->{'ec'},
#					$orth_annotation->{'tc'},
#				));
#		for my $d (@dbs) { 
#			if ($PtoANN->{$genes{$d}}->{'locus_tag'}) {
#				print $OUT "\t" . $PtoANN->{$genes{$d}}->{'locus_tag'};
#			} else {
#				print $OUT "\t$genes{$d}";
#			}
#		} 
#		print $OUT "\n";
    }
}

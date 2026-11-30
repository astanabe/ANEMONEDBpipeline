use strict;

# Usage:
#   find folder -name community_qc3nn_target.tsv.xz | sort | perl combinememberscommunity.pl > community_qc3nn_target_combined.tsv
# File names of xz-compressed community files are read from STDIN (one file per line).
# Columns are aligned by column names because number of columns differs among runs
# (e.g. "ncopiesperml" exists only in runs with internal standard and concentration tables).
# Missing cells are filled by "NA".

my $filehandleinput1;

# column names in order of appearance
my @columns;
my %columns;
# rows of each header
my @headers;
my %header2rows;

{
	my $currentheader;
	open($filehandleinput1, "xargs -r -d '\\n' xz -dc |") or die(__LINE__ . ": Cannot run xz.\n");
	while (<$filehandleinput1>) {
		s/\r?\n?$//;
		if (/^samplename(?:\t|$)/) {
			$currentheader = $_;
			if (!exists($header2rows{$currentheader})) {
				push(@headers, $currentheader);
				$header2rows{$currentheader} = [];
				foreach my $column (split(/\t/, $currentheader, -1)) {
					if (!exists($columns{$column})) {
						$columns{$column} = scalar(@columns);
						push(@columns, $column);
					}
				}
			}
		}
		elsif (/\S/) {
			if (!defined($currentheader)) {
				die(__LINE__ . ": Header line was not found.\n");
			}
			push(@{$header2rows{$currentheader}}, $_);
		}
	}
	close($filehandleinput1);
	if ($?) {
		die(__LINE__ . ": Cannot read input files correctly.\n");
	}
}

if (@columns) {
	my $header = join("\t", @columns);
	print(STDOUT $header . "\n");
	foreach my $currentheader (@headers) {
		if ($currentheader eq $header) {
			foreach my $row (@{$header2rows{$currentheader}}) {
				print(STDOUT $row . "\n");
			}
		}
		else {
			my @positions;
			foreach my $column (split(/\t/, $currentheader, -1)) {
				push(@positions, $columns{$column});
			}
			foreach my $row (@{$header2rows{$currentheader}}) {
				my @row = split(/\t/, $row, -1);
				my @newrow = ('NA') x scalar(@columns);
				for (my $i = 0; $i < scalar(@positions) && $i < scalar(@row); $i ++) {
					$newrow[$positions[$i]] = $row[$i];
				}
				print(STDOUT join("\t", @newrow) . "\n");
			}
		}
	}
}

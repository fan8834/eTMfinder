## use RNAduplex as a pre-ﬁlter

use strict;
use warnings;
use Getopt::Long;
use Cwd qw/abs_path/;
use List::Util qw/min/;
use File::Basename qw/dirname basename/;
use File::Temp qw/tempdir/;

## Dependency
my $rnaduplex = "/usr/local/bin/RNAduplex -T 20";
my $watsoncrick = watsoncrick();

my ($work_dir, $temp_dir);
my ($mirna_path, $library_path, $mbs_path, $output_path);
my ($mirna_id, $mirna_seq, $library_id, $library_seq); # $library_seq is a hash reference
my ($mbs_hash, $etm_hash);

GetOptions (
	"q|query=s"				=> \$mirna_path,
	"l|library=s"			=> \$library_path,
	"o|output=s"			=> \$output_path,
);

$work_dir = dirname(abs_path($0));
$temp_dir = "$work_dir/../temp";
$output_path = "$work_dir/../results/etmfinder_results.txt" unless $output_path;
die "$output_path exsits!" if -e $output_path;

############################  Main program  #############################

$temp_dir = create_temp_folder($temp_dir);
($mirna_id,   $mirna_seq)   = read_mirna($mirna_path);
($library_id, $library_seq) = read_library($library_path);
add_pmbs_to_lib($mirna_seq); # perfect mirna binnding site
# scan mirna biding site in library using vienna rnaduplex >tempdir/xxx.vie
$mbs_path = scan_mbs($mirna_seq, $library_seq);
$mbs_hash = parse_mbs($mbs_path);
# print mirna biding site >tempdir/xxx.mbs
$etm_hash = screen_mbs($mbs_hash);
print_mbs($mbs_hash, $temp_dir);
print_etm($etm_hash, $output_path);

#############################  Subroutines  #############################

sub create_temp_folder {
	my $temp_dir = shift;
	system "mkdir $temp_dir" unless -e $temp_dir;
	$temp_dir = tempdir("etmHunter_job_XXXXXXXXX", DIR => $temp_dir);
	return $temp_dir;
}

sub read_mirna {
	my $path = shift;
	my %fa = read_fasta($path);
	my @id = keys %fa;
	die "Ensure mirna file contains only one seq: $path\n" unless (scalar @id) == 1;
	my $id = shift @id; my $seq = $fa{$id};
	$id =~ s/-[53]p//; $id =~ m/(miR.*)/; $id = $1;
	return ($id, $seq);
}

sub read_library {
	my $path = shift;
	my $id = basename($library_path);
	$id =~ s/\.(fa|fasta)$//;
	my %fa = read_fasta($path);
	return ($id, \%fa);
}

sub add_pmbs_to_lib {
	my $mirna_seq = shift;
	die "KEY(perfectmatch) already exists in the HASH(mbs)\n" if exists $library_seq->{'perfectmatch'};
	my $pmbs_seq = $mirna_seq; $pmbs_seq =~ tr/AUCG/UAGC/;
	$pmbs_seq = reverse $pmbs_seq; $pmbs_seq = 'aa' . $pmbs_seq . 'aa';
	$library_seq->{'perfectmatch'} = $pmbs_seq;
	return 1;
}

sub scan_mbs {
	my $mir_seq = shift;
	my $library_seq = shift;
	my $mbs_path = "$temp_dir/$mirna_id" . "_$library_id.vie";
	for my $id (sort keys %$library_seq) {
		my $seq = $library_seq->{$id};
		open my $rnaduplex_stdin, '|-', "$rnaduplex >> $mbs_path"
			or die "Unable to execute $rnaduplex: $!";
		print $rnaduplex_stdin ">$mirna_id\n$mirna_seq\n>$id\n$seq\n";
		close $rnaduplex_stdin;
	}
	return $mbs_path;
}

sub parse_mbs {
	my $mbs_path = shift;
	my $mbs_hash = {};
	open MBS, "<", $mbs_path or die "Unable to read $mbs_path: $!";
	while(my $mirna_line = <MBS>) {
		my $target_line = <MBS>; 
		my $interaction_line = <MBS>;

		chomp $mirna_line;
		$mirna_line  =~ /^>(\S+)$/ or die "Unable to recognize mirna id: $!";
	  $mirna_id eq $1 or die "inconsistent mirna id: $!";

	  my ($target_id, $target_seq);
	  chomp $target_line;
	  $target_line =~ /^>(\S+)$/ or die "Unable to recognize target id: $!";
	  $target_id = $1; 
	  exists $library_seq->{$target_id}  or die "Unable to find $target_id in $library_id: $!";
	  $target_seq = $library_seq->{$target_id};

	  my ($mirna_bracket, $target_bracket, $mfe);
	  chomp $interaction_line;
		$interaction_line =~ /^([\(\.]+)&([\)\.]+)\s+(\d+),(\d+)\s+:\s+(\d+),(\d+)\s+\(([0-9\.\- ]+)\)$/
			or die "Unable to recognize mirna:target interaction in dot-bracket notation: $interaction_line\n";
		($mirna_bracket, $target_bracket, $mfe) = ($1, $2, $7);
		## fill mirna end
		my ($mirna_start, $mirna_end, $target_start, $target_end) = ($3, $4, $5, $6);
		my ($mirna_length, $target_length) = (length($mirna_seq), length($target_seq));
		if ($mirna_start > 1) { $mirna_bracket  = '.' x ($mirna_start - 1) . $mirna_bracket }
		if ($mirna_end < $mirna_length) { $mirna_bracket  = $mirna_bracket . '.' x ($mirna_length - $mirna_end) }
		## trim terminal dot in $target_bracket
		if ($target_bracket =~ s/^(\.+)//) { $target_start = $target_start + length($1) }
		if ($target_bracket =~ s/(\.+)$//) { $target_end   = $target_end   - length($1) }
		## fill end in $target_bracket
		if ($mirna_bracket =~ /^(\.+)/) {
			$target_bracket = $target_bracket . '.' x min(length($1), ($target_length - $target_end));
			$target_end += length($1);
			$target_bracket = $target_bracket . ' ' x ($target_end - $target_length) if $target_end > $target_length;
		}
		if ($mirna_bracket =~ /(\.+)$/) {
			$target_bracket = '.' x min(length($1), ($target_start - 1)) . $target_bracket;
			$target_start -= length($1);
			$target_bracket = ' ' x (1 - $target_start) . $target_bracket if $target_start < 1;
		}
		## fill end in $target_seq
		if ($target_start >= 1 && $target_end <= $target_length) {
			$target_seq = substr($target_seq, $target_start - 1, $target_end - $target_start + 1);
		} elsif ($target_start < 1 && $target_end <= $target_length) {
			$target_seq = substr($target_seq, 0, $target_end);
			$target_seq = ' ' x (1 - $target_start) . $target_seq;
		} elsif ($target_start >= 1 && $target_end > $target_length) {
			$target_seq = substr($target_seq, $target_start - 1, $target_length - $target_start + 1);
			$target_seq = $target_seq . ' ' x ($target_end - $target_length);
		} else {
			$target_seq = substr($target_seq, 0 , $target_length);
			$target_seq = ' ' x (1 - $target_start) . $target_seq . ' ' x ($target_end - $target_length);
		}
		## T -> U
		$target_seq =~ s/T/U/g;
		## test1
		test1($mirna_seq, $target_seq, $mirna_bracket, $target_bracket);
		## bracket to hybrid diagram
		my (@mirna_seq, @target_seq, @mirna_bracket, @target_bracket);
		@mirna_seq  = split //, $mirna_seq;
		@target_seq = split //, $target_seq;
		@mirna_bracket  = split //, $mirna_bracket;
		@target_bracket = split //, $target_bracket;

		my (@mirna_35, @target_53, @cigar_35);
		## mirna35  -> 3'..mirna..5'
		## cigar35  -> 3'..cigar..5'
		## target35 -> 5'..targt..3'
		my ($mirna_seq_3, $target_seq_5, $mirna_bracket_3, $target_bracket_5) = ('.', '.', '.', '.');

		while (@mirna_seq || @target_seq) {
			if ($mirna_bracket_3 eq '.' && $target_bracket_5 eq ')') {
				$mirna_seq_3  = pop @mirna_seq;
				$mirna_bracket_3  = pop @mirna_bracket;
			} elsif ($mirna_bracket_3 eq '(' && $target_bracket_5 eq '.') {
				$target_seq_5 = shift @target_seq;
				$target_bracket_5 = shift @target_bracket;
			} else  {
      	##test2
      	test2($mirna_bracket_3, $target_bracket_5);
				$mirna_seq_3  = pop @mirna_seq;
				$target_seq_5 = shift @target_seq;
				$mirna_bracket_3  = pop @mirna_bracket;
				$target_bracket_5 = shift @target_bracket;
			}

			if ($mirna_bracket_3 eq '.' && $target_bracket_5 eq ')') {
				push @mirna_35,  $mirna_seq_3;
				push @target_53, '-';
				push @cigar_35, 'D';
			} elsif ($mirna_bracket_3 eq '(' && $target_bracket_5 eq '.') {
				push @mirna_35,  '-';
				push @target_53, $target_seq_5;
				push @cigar_35, 'I';
			} elsif ($mirna_bracket_3 eq '.' && $target_bracket_5 eq '.') {
				push @mirna_35,  $mirna_seq_3;
				push @target_53, $target_seq_5;
				push @cigar_35, 'X';
			} else  {
				push @mirna_35,  $mirna_seq_3;
				push @target_53, $target_seq_5;
				push @cigar_35, $watsoncrick->{uc($mirna_seq_3.$target_seq_5)};
			}
		}
		## test3
		test3(\@mirna_seq, \@target_seq, \@mirna_bracket, \@target_bracket);
		## build mbs hash
		my ($mirna_35, $cigar_35, $target_53);
		$mirna_35  = join('', @mirna_35);
		$cigar_35  = join('', @cigar_35);
		$target_53 = join('', @target_53);
		$mbs_hash->{$target_id}->{'mirna_35'}  = $mirna_35;
		$mbs_hash->{$target_id}->{'cigar_35'}  = $cigar_35;
		$mbs_hash->{$target_id}->{'target_53'} = $target_53;
		$mbs_hash->{$target_id}->{'mfe'}       = $mfe;
	}
	close MBS;

	## mfe ratio
	test4($mbs_hash);
	my $pmbs_mfe = $mbs_hash->{'perfectmatch'}->{'mfe'};
	for my $target_id (keys %$mbs_hash) {
		my $mfe = $mbs_hash->{$target_id}->{'mfe'};
		my $mfe_ratio = $mfe / $pmbs_mfe; $mfe_ratio = sprintf "%.2f", $mfe_ratio;
		$mbs_hash->{$target_id}->{'mfe_ratio'} = $mfe_ratio;
	}

	return $mbs_hash;
}


#############################  FILTER  #############################

sub screen_mbs {
	my $mbs_hash = shift;
	my $etm_hash;
	
	for my $target_id (sort {$mbs_hash->{$a}->{'mfe'} <=> $mbs_hash->{$b}->{'mfe'}} keys %$mbs_hash) {
		my $mirna_35  = $mbs_hash->{$target_id}->{'mirna_35'};
		my $cigar_35  = $mbs_hash->{$target_id}->{'cigar_35'};
		my $target_53 = $mbs_hash->{$target_id}->{'target_53'};
		my $mfe       = $mbs_hash->{$target_id}->{'mfe'};
		my $mfe_ratio = $mbs_hash->{$target_id}->{'mfe_ratio'};
		my $cigar_53  = reverse $cigar_35;

		#print "$mirna_35\n$cigar_35\n$target_53\n$mfe\n$mfe_ratio\n$cigar_53\n\n";
		next unless mfe_ratio_filter($mfe_ratio);
	# next unless seed_mismatch_filter($cigar_53);
	# next unless total_mismatch_filter($cigar_53);
	# next unless consecutive_mismatch_filter($cigar_53);

		my ($type, $tme) = idx_sort($cigar_53);
		next unless $type;

		$mbs_hash->{$target_id}->{'type'} = $type;
		$mbs_hash->{$target_id}->{'tme'}  = $tme;
		
		$etm_hash->{$target_id} = $mbs_hash->{$target_id};
	}

	return $etm_hash;
}

sub mfe_ratio_filter  {
	my $mfe_ratio = shift;
	return 0 if $mfe_ratio < 0.6;
	return 1;
}

sub idx_sort {
	my $cigar_53 = shift;
	my ($type, $tme) = ('',''); ##target mimic element

	## PERFECT
	if ($cigar_53 =~ /^M+$/) {
		return ('m', 'PERFECT');
	}
	## I-type
	if ($cigar_53 =~ /I/) {
		($type, $tme) = i_filter($cigar_53, $type, $tme);
	}

	## D-type
	if ($cigar_53 =~ /D/) {
		($type, $tme) = d_filter($cigar_53, $type, $tme);
	}

	## X-type
	if ($cigar_53 =~ /X/) {
		($type, $tme) = x_filter($cigar_53, $type, $tme);
	}

	if    ($type =~ /0/) {return ('' ,'');}
	else  {return ($type, $tme);}

}

sub i_filter {
	my ($cigar_53, $type, $tme) = @_;
	my ($type_i, $tme_i) = ('','');

	my $cum_len = 0;
	while ($cigar_53 =~ /I+/g) {
    my $pos = $-[0] - $cum_len;
    my $len = $+[0] - $-[0];
    $cum_len += $len;
    if ($pos >= 5 && $pos <=13 && $len <= 7) {
    	$tme_i .= 'I'.$len.'G'.$pos.'-'.($pos+1);
    	$type_i = 'i';
    } elsif ($len > 7) {
    	$type_i = '0';
    }
	}
	$type .= $type_i; $tme .= $tme_i; 
	#print "$cigar_53\n$type\n$tme\n";
	return ($type, $tme);
}

sub d_filter {
	my ($cigar_53, $type, $tme) = @_;
	my ($type_d, $tme_d) = ('','');

	$cigar_53 =~ s/I//g;
	while ($cigar_53 =~ /D+/g) {
    my $pos = $-[0] + 1;
    my $len = $+[0] - $pos + 1;
    if    ($pos == 10 && $len == 1) { $tme_d .= 'D1G10'; $type_d = 'd'; }
    elsif ($pos == 11 && $len == 1) { $tme_d .= 'D1G11'; $type_d = 'd'; }
    elsif ($pos <= 12 && $pos >= 8 && $len == 2) { $tme_d .= 'D2'.'G'.$pos.'-'.($pos+1); $type_d = 'd'; }
    elsif ($len >= 4) {$type_d = '0';} 
   }
	$type .= $type_d; $tme .= $tme_d; 
	#print "$cigar_53\n$type\n$tme\n";
	return ($type, $tme);
}

sub x_filter {
	my ($cigar_53, $type, $tme) = @_;
	my ($type_x, $tme_x) = ('','');

	$cigar_53 =~ s/I//g;
	while ($cigar_53 =~ /X+/g) {
    my $pos = $-[0] + 1;
    my $len = $+[0] - $pos + 1;
    if    ($pos == 10 && $len == 1) { $tme_x .= 'X1G10'; $type_x = 'x'; }
    elsif ($pos == 11 && $len == 1) { $tme_x .= 'X1G11'; $type_x = 'x'; }
    elsif ($pos <= 11 && $pos >= 8 && $len == 2) { $tme_x .= 'X2'.'G'.$pos.'-'.($pos+1); $type_x = 'x'; }
   	elsif ($len >=4) {$type_x = '0';}
   }
	$type .= $type_x; $tme .= $tme_x;
	#print "$cigar_53\n$type\n$tme\n";
	return ($type, $tme);
}

#############################  Printer  #############################

sub print_mbs {
	my ($mbs_hash, $temp_dir) = @_;
	my $output_path = "$temp_dir/$mirna_id" . "_$library_id.mbs";

	open MBS, ">", $output_path or die "Unable to write $output_path: $!";

	my $id_length_max = 0;
	for my $target_id (keys %$mbs_hash)  {
		next if $target_id eq 'perfectmatch';
		my $id_length = length($target_id);
		$id_length_max = $id_length if $id_length > $id_length_max;
	}
	my $format = "%-${id_length_max}s  %s\n" x 4 . "\n";

	for my $target_id (sort { $mbs_hash->{$a}->{'mfe'} <=>  $mbs_hash->{$b}->{'mfe'} } keys %$mbs_hash) {
		next if $target_id eq 'perfectmatch';
		my $mirna_35  = $mbs_hash->{$target_id}->{'mirna_35'};
		my $cigar_35  = $mbs_hash->{$target_id}->{'cigar_35'};
		my $target_53 = $mbs_hash->{$target_id}->{'target_53'};
		my $mfe       = $mbs_hash->{$target_id}->{'mfe'};
		my $mfe_ratio = $mbs_hash->{$target_id}->{'mfe_ratio'};
		my $colondot_35 = cigar2colondot($cigar_35);
		my $ruler_35 = xlocator($cigar_35);
		printf MBS "$format",
			''        , "    $ruler_35    ",
			$mirna_id , "3'..$mirna_35..5'"  ,
			$mfe_ratio, "    $colondot_35    ",
			$target_id, "5'..$target_53..3'" ,
	}

	close MBS;
}

sub print_etm {
	my ($etm_hash, $output_path) = @_;
	my @target_id = keys %$etm_hash;
	return if $#target_id == 0 && $target_id[0] eq 'perfectmatch';

	open ETM, ">", $output_path or die "Unable to write $output_path: $!";
	my $id_length_max = 0;
	for my $target_id (@target_id)  {
		#next if $target_id eq 'perfectmatch';
		my $id_length = length($target_id);
		$id_length_max = $id_length if $id_length > $id_length_max;
	}
	my $format = "%s\n" . "%-${id_length_max}s  %s\n" x 4 . "\n";
	for my $target_id (sort { $etm_hash->{$a}->{'mfe'} <=> $etm_hash->{$b}->{'mfe'} } @target_id) {
		#next if $target_id eq 'perfectmatch';
		my $mirna_35  = $etm_hash->{$target_id}->{'mirna_35'};
		my $cigar_35  = $etm_hash->{$target_id}->{'cigar_35'};
		my $target_53 = $etm_hash->{$target_id}->{'target_53'};
		my $mfe       = $etm_hash->{$target_id}->{'mfe'};
		my $mfe_ratio = $etm_hash->{$target_id}->{'mfe_ratio'};
		my $type      = $etm_hash->{$target_id}->{'type'};
		my $tme       = $etm_hash->{$target_id}->{'tme'} || "";
		my $colondot_35 = cigar2colondot($cigar_35);
		my $ruler_35 = xlocator($cigar_35);
		printf ETM "$format",
			"mfe:$mfe mfe_ratio:$mfe_ratio type:$type pattern:$tme",
			''        , "    $ruler_35    ",
			$mirna_id , "3'..$mirna_35..5'"  ,
			''        , "    $colondot_35    ",
			$target_id, "5'..$target_53..3'" ,
	}
	close ETM;
}

sub cigar2colondot {
	my $cigar = shift;
	my $colondot = $cigar;
	$colondot =~ s/M/:/g;
	$colondot =~ s/m/./g;
	$colondot =~ s/I/ /g;
	$colondot =~ s/X/ /g;
	$colondot =~ s/D/ /g;
	return $colondot;
}

sub xlocator {
	my $cigar_35 = shift;

	my $cigar_53 = reverse $cigar_35;
	$cigar_53 = uc $cigar_53;
	$cigar_53 = ' ' x length($1) . $cigar_53 if $cigar_53 =~ s/^(X+)//;
	$cigar_53 = $cigar_53 . ' ' x length($1) if $cigar_53 =~ s/(X+)$//;

	my @cigar_53 = split //, $cigar_53;
	my ($g, $previous_operator, $current_operator, $ruler_53) = (1, '', '', '');
	my @nonpair = ('X');

	for my $i (0..$#cigar_53+1) {
		my $operator = 'M';
		$operator = $cigar_53[$i] if $i <= $#cigar_53;

		if ($operator eq 'I') {
			$nonpair[0] = 'I';
			push @nonpair, $g;
		} elsif ($operator eq 'X') {
			push @nonpair, $g;
		} elsif ($operator eq 'D') {
			push @nonpair, $g;
		} elsif ($operator eq 'M' || $operator eq ' ') {

			if ($#nonpair == 0) {
				$ruler_53 .= ' ';
			} elsif ($nonpair[0] eq 'I') {
				$ruler_53 = substr($ruler_53, 0, length($ruler_53) - 1);
				$ruler_53 .= ($nonpair[1] - 1) % 10;
				$ruler_53 .= ' ' x $#nonpair;
#				$ruler_53 .= $nonpair[-1] % 10;
				$ruler_53 .= $g % 10;
				@nonpair = ('X');
			} elsif ($nonpair[0] eq 'X') {
				if ($#nonpair == 1) {
					$ruler_53 = $ruler_53 . $nonpair[1] % 10 . ' ';
				}	else {
					$ruler_53 = $ruler_53 . $nonpair[1] % 10 . ' ' x ($#nonpair - 2) . $nonpair[-1] % 10 . ' ';
				}
				@nonpair = ('X');
			}  else {
				die "xlocator error: $!";
			}

		} else {
			die "xlocator error: $!";
		}

		$g++ if $operator ne 'I';
	}

	$ruler_53 = substr($ruler_53, 0, length($ruler_53) - 1);
	my $ruler_35 = reverse $ruler_53;
	return $ruler_35;
}

#############################  Function  #############################

sub watsoncrick {
	my %watsoncrick = (
		'AA' => 'X', 'AG' => 'X', 'AC' => 'X', 'AU' => 'M',
		'GA' => 'X', 'GG' => 'X', 'GC' => 'M', 'GU' => 'm',
		'CA' => 'X', 'CG' => 'M', 'CC' => 'X', 'CU' => 'X', 
		'UA' => 'M', 'UG' => 'm', 'UC' => 'X', 'UU' => 'X', 
		'A ' => ' ', 'G ' => ' ', 'C ' => ' ', 'U ' => ' ', 
		' A' => ' ', ' G' => ' ', ' C' => ' ', ' U' => ' ', 
	);
	return \%watsoncrick;
}

sub read_fasta {
	my $fasta_path = shift;
	open FASTA, "<", $fasta_path or die "Unable to read $fasta_path: $!";
	my %fasta;
	my ($id, $seq) = (0,0);
	while(my $line = <FASTA>) {
		chomp $line;
    $line =~ s/\r//g; ##very important
		next if $line =~ /^\s*$/;
		if ($line =~ /^>([^|\s]*)/) {
			die "key $id exsits: $!" if (exists $fasta{$id});
			$fasta{$id} = $seq;
			$id = $1;
			$seq = "";
		} else {
			$seq .= $line;
		}
	}
	$fasta{$id} =  $seq;
	delete $fasta{0};
	close FASTA;
	return %fasta;
}

###############################  test  ###############################

sub test1 {
	my ($mirna_seq, $target_seq, $mirna_bracket, $target_bracket) = @_;
	my ($mirna_dot_count, $target_dot_count, $mirna_bracket_count, $target_bracket_count);
	$mirna_dot_count  = () = $mirna_bracket  =~ /[\. ]/g;
	$target_dot_count = () = $target_bracket =~ /[\. ]/g;
	$mirna_bracket_count  = () = $mirna_bracket   =~ /\(/g;
	$target_bracket_count = () = $target_bracket  =~ /\)/g;
	die "test 1 failed: $!" if ($mirna_bracket_count !=  $target_bracket_count)
	 || ($mirna_dot_count - $target_dot_count) != (length($mirna_seq) - length($target_seq));
}

sub test2 {
	my ($mirna_bracket_3, $target_bracket_5) = @_;
	die "test 2 failed: $!" unless ($target_bracket_5 eq ' ')
   || ($mirna_bracket_3 eq '.' && $target_bracket_5 eq '.')
   || ($mirna_bracket_3 eq '(' && $target_bracket_5 eq ')');
}

sub test3 {
	my ($mirna_seq, $target_seq, $mirna_bracket, $target_bracket) = @_;
	die "test 3 failed: $!" unless 
	 scalar(@$mirna_seq) == 0 &&
	 scalar(@$target_seq) == 0 &&
	 scalar(@$mirna_bracket) == 0 &&
	 scalar(@$target_bracket) == 0 ;
}

sub test4 {
	my $mbs_hash = shift;
	die "test 4 failed: unable to find key 'perfectmatch' in the HASH(mbs)\n"
		unless exists $mbs_hash->{'perfectmatch'};
	my $cigar_35 = $mbs_hash->{'perfectmatch'}->{'cigar_35'};
	my $cigar_pm = 'M' x length($mirna_seq);
	die "test 4 failed: $!" unless $cigar_35 =~ /^$cigar_pm$/;
}

__END__
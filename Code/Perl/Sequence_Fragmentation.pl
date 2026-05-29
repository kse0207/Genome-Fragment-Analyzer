use strict;
use Bio::SeqIO;

my $sInputFile    = @ARGV[0];
my $sOutputFolder = @ARGV[1];
my $sOutputPrefix = @ARGV[2];
my $iFrag_Length  = @ARGV[3];			
my $iInterval     = @ARGV[4];	

my %hFragment_Data = ();


unless(-d $sOutputFolder){				
	system ("mkdir ".$sOutputFolder);
}
print "==========================================\n";
print "Processing ".$sInputFile."\n";
funcProcessing($sInputFile,$iFrag_Length,$iInterval);

my $sOutputFile = $sOutputFolder."/".$sOutputPrefix."_length_".$iFrag_Length."_Interval_".$iInterval.".fasta";

open(hOut,">".$sOutputFile) or die;
my @aFragments = keys(%hFragment_Data);
my $iSeqCnt = 0;
foreach my $sCurSeq(@aFragments){
	$iSeqCnt++;
	print hOut ">Fragment".$iSeqCnt."\n";
	print hOut $sCurSeq."\n";
}
close(hOut);

print "==========================================\n";
print "Processing Finished!!\n";

sub funcProcessing{
	my $sInputFile    = shift;
	my $iLength       = shift;
	my $iInterval     = shift;
	
	my $oFasta = Bio::SeqIO->new(-file=>$sInputFile, -format=>'fasta');		
	
	while (my $oSeq = $oFasta->next_seq()){
		my $sAccNo = $oSeq->display_id();
		my $sCountry = $oSeq->desc();
		my $sSeq = $oSeq->seq();
				
		for (my $i=0;$i<=length($sSeq);$i=$i+$iInterval){
			my $sFragment = substr($sSeq,$i,$iFrag_Length);				
			if (length($sFragment)>=$iFrag_Length){						
				$hFragment_Data{$sFragment} = 1;
			}
		}
	}
}

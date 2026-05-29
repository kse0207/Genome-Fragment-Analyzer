use strict;
use Bio::SeqIO;
use Statistics::R;

my $sFullSeqFile  = $ARGV[0];
my $sFragmentFile = $ARGV[1];
my $sCountry_Data = $ARGV[2];
my $sOutputFile   = $ARGV[3];

my %hFull_SeqData   = ();
my @aFragments      = ();
my %hCountry_by_Seq = ();
my %hCountry_Cnt    = ();

open(hIn, $sCountry_Data) or die;
my $iTotalStain = 0;
while(my $sLine = <hIn>){
	$sLine =~s/[\n\r]+//g;
	$iTotalStain++;
	
	my @aLines = split("\t",$sLine);
	$hCountry_by_Seq{$aLines[0]} = $aLines[1];
	
	if(!exists $hCountry_Cnt{$aLines[1]}){
		$hCountry_Cnt{$aLines[1]} = 1;
	}else{
		$hCountry_Cnt{$aLines[1]} = $hCountry_Cnt{$aLines[1]}+1;
	}
}
close(hIn);

func_Fasta_Processing1($sFullSeqFile);			
func_Fasta_Processing2($sFragmentFile);

my @aCountry_list = sort(keys(%hCountry_Cnt));
my @aFullSeq_IDs  = sort(keys(%hFull_SeqData));


my $oR = Statistics::R->new();
open(hOut, ">".$sOutputFile) or die;
print hOut "Sequence";
foreach my $sCurCountry(@aCountry_list){
	print hOut "\t".$sCurCountry;
}
print hOut "\tTotal Strain";
print hOut "\tExpected\tOddsratio\tp-vlaue"x($#aCountry_list+1);
print hOut "\n";

foreach my $sCurSeq(sort(@aFragments)){
	my %hStrain_by_Seq = ();
	print "Sequence ".$sCurSeq." is processing\n";
	print hOut $sCurSeq;
	foreach my $sCurCountry(@aCountry_list){
		my %hStrain_by_Country = ();
		foreach my $sCurID(@aFullSeq_IDs){
			if($sCurID =~/$sCurCountry/ && $hFull_SeqData{$sCurID} =~/$sCurSeq/){
				my @aIDs = split("_",$sCurID);
				$hStrain_by_Country{$aIDs[0]} = 1;
			}
		}
		print hOut "\t".keys(%hStrain_by_Country);
		$hStrain_by_Seq{$sCurCountry} = keys(%hStrain_by_Country);
		if($hStrain_by_Seq{"Total"} eq ""){
			$hStrain_by_Seq{"Total"} = keys(%hStrain_by_Country);
		}else{
			$hStrain_by_Seq{"Total"} = $hStrain_by_Seq{"Total"} + keys(%hStrain_by_Country);
		}
	}
	print hOut "\t".$hStrain_by_Seq{"Total"};
	
	foreach my $sCurCountry(@aCountry_list){
		my $fExpected = ($hCountry_Cnt{$sCurCountry}/$iTotalStain)*$hStrain_by_Seq{"Total"};
		my $sCommand1 = 'c('.$iTotalStain.','.$hStrain_by_Seq{"Total"}.')';
		my $sCommand2 = 'c('.$hCountry_Cnt{$sCurCountry}.','.$hStrain_by_Seq{$sCurCountry}.')';
		$oR -> run($sCommand1);
		$oR -> run($sCommand2);
		my $sTable = 'cbind('.$sCommand1.','.$sCommand2.')';
		$oR -> run($sTable);
		my $sTest = 'result <- fisher.test('.$sTable.')';
		$oR -> run($sTest);
		
		my $sOddsratio = $oR->get('result$estimate');
		my $sPvalue    = $oR->get('result$p.value'); 
		
		print hOut "\t".$fExpected;
		print hOut "\t".$sOddsratio;
		print hOut "\t".$sPvalue;
	}
	print hOut "\n";
		
}
$oR->stop();
close(hOut);

sub func_Fasta_Processing1{
	my $sInputFile1 = shift;
	my $oFasta = Bio::SeqIO->new(-file=>$sInputFile1, -format=>'fasta');
	while(my $oSeq = $oFasta->next_seq()){
		my $sAccNo1 = $oSeq->display_id();
		my $sDesc  = $oSeq->desc();
		my $sSeq = $oSeq->seq();
		
		$hFull_SeqData{$sAccNo1." ".$sDesc} = $sSeq;
	}
}
sub func_Fasta_Processing2{
	my $sInputFile2 = shift;
	my $oFasta = Bio::SeqIO->new(-file=>$sInputFile2, -format=>'fasta');
	while(my $oSeq =$oFasta->next_seq()){
		my $sAccNo2 = $oSeq->display_id();
		my $sDesc  = $oSeq->desc();
		my $sSeq = $oSeq->seq();
		
		push(@aFragments,$sSeq);
	}
}

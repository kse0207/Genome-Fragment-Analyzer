use strict;
use Bio::SeqIO;

my $sInputFolder        = $ARGV[0];
my $sCountryData        = $ARGV[1];
my $sOutpueFile         = $ARGV[2];
my $sAcc_Country_Output = $ARGV[3];

my @aGenBankFiles = glob($sInputFolder."/*");
my %hCountry_by_File = ();
my %hCountry_by_ACC  = ();

open(hIn, $sCountryData) or die;
while(my $sLine = <hIn>){
	$sLine =~s/[\n\r]+//g;
	my @aLines = split("\t",$sLine);
	$hCountry_by_File{$aLines[0]} = $aLines[1];
}
close(hIn);


my $iFileCnt = 0;
my $sCountry = "";
open (hOut,">".$sOutpueFile) or die;
print "==========================================\n";
foreach my $sCurGbFile (@aGenBankFiles) {
	$iFileCnt++;
	my $sCnt = sprintf("%04d",$iFileCnt);
	my @aFileNames = split("\/",$sCurGbFile);
	$sCountry = $hCountry_by_File{$aFileNames[1]};	
	
	print "Processing ".$iFileCnt.": ".$aFileNames[1]."\n";
	funcGenBankProcessing($sCurGbFile);
} 
close(hOut);

open (hOut, ">".$sAcc_Country_Output) or die;
my @aAccIDs = keys(%hCountry_by_ACC);
foreach my $sCurID(@aAccIDs){
	print hOut $sCurID."\t".$hCountry_by_ACC{$sCurID}."\n";
}

print "==========================================\n";
print "Processing Finished!!\n";


sub funcGenBankProcessing {
	my $sGenBankFile = shift;
	my $oGbk = Bio::SeqIO->new(-file => $sGenBankFile, -format => 'genbank');

	while(my $oSeq = $oGbk->next_seq()){
		my $iCDS_Cnt = 0;
		my $sSeqId   = "";

		foreach my $oCurFeat($oSeq->get_SeqFeatures()) {
			eval {
				$sSeqId = $oSeq->display_id();
			};
			if ($@) {
				if ($@ =~ m/asking for tag value that does not exist/) {
					$sSeqId = "None";
				}
			}
			$hCountry_by_ACC{$sSeqId} = $sCountry;
			if ($oCurFeat->primary_tag eq "CDS") {
				$iCDS_Cnt++;
				my @aAminoAcid = ();
				eval {
					@aAminoAcid	= $oCurFeat->get_tag_values("translation");
				};
				if ($@) {
					if ($@ =~ m/asking for tag value that does not exist/) {
						$aAminoAcid[0]="None";
					}
				}
				
				print hOut ">".$sSeqId."_".$iCDS_Cnt."  ".$sCountry."\n";
				print hOut $aAminoAcid[0]."\n";
			
			}
		}
	}
}
close(hOut);


#This script is to obtain a single mean value of genetic diversity (theta) for each population

#Library
library(ggplot2)

argv = commandArgs(TRUE)
#Argument #1 is the file
input_file = argv[1]

#Read it 
thetas.Windows=read.table(input_file, header=F, stringsAsFactors = FALSE)
#Add column names
colnames(thetas.Windows)=c("#(indexStart,indexStop)(firstPos_withData,lastPos_withData)(WinStart,WinStop)", "Chr", 
"WinCenter", "tW","tP","tF", "tH", "tL", "Tajima", "fuf", "fud", "fayh", "zeng","nSites")

#What does it look like?
head(thetas.Windows)

#Make sure they are numeric
thetas.Windows$tW = as.numeric(thetas.Windows$tW)
thetas.Windows$tP = as.numeric(thetas.Windows$tP)
thetas.Windows$Tajima = as.numeric(thetas.Windows$Tajima)
thetas.Windows$nSites=as.numeric(thetas.Windows$nSites)

#Obtain the mean theta for each window and overall mean for the whole population
thetas.Windows$mean_tW = thetas.Windows$tW/thetas.Windows$nSites
thetas.Windows$mean_tP = thetas.Windows$tP/thetas.Windows$nSites

cat(paste(input_file,"overall mean of tW is", mean(thetas.Windows$mean_tW, na.rm= T)), "\n")
cat(paste(input_file,"overall mean of tP is", mean(thetas.Windows$mean_tP, na.rm= T)), "\n")
cat(paste(input_file,"overall mean Tajima's D is ", mean(thetas.Windows$Tajima, na.rm= T)), "\n")

#Any different if I do it the otherway around, get one mean for the thetas in one go. 
cat(paste(input_file,"overall mean of tW (m2) is", sum(thetas.Windows$tW, na.rm= T)/sum(thetas.Windows$nSites)), "\n")
cat(paste(input_file,"overall mean of tP (m2) is", sum(thetas.Windows$tP, na.rm= T)/sum(thetas.Windows$nSites)), "\n")
cat(paste(input_file,"overall mean Tajima's D (m2) is ", mean(thetas.Windows$Tajima, na.rm= T)), "\n")

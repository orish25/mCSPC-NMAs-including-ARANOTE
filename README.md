# mCSPC-NMA-publication
Code and data for mCSPC NMA publication

OpenBUGS must be installed to run these analyses. This is a separate software to R and RStudio and can be downloaded from the link below:
https://drive.google.com/file/d/1u9mPlSYCw3yK4YHyNzyT_0JDzg2yoTiR/view?usp=drive_link 

# Data lineage and folder structure
Each individual analysis folder contains:
- a code subfolder with the corresponding R scripts 
- a data subfolder with the final inputs derived from the systematic literature review (SLR)
- an output subfolder with the cross effects tables from the NMAs
- a log subfolder with the execution log

Running the R scripts generates the analysis results from the inputs.

# Instructions on running aggregate data models
These apply to all analyses i.e., base case proportional hazards, class effects, inconsistency, safety, subgroup analyses and various sensitivity analyses. We focus on the OS base case analysis as an example.

Load the mCSPC_OS_doublet_ITT_final_FE script into your working space
Installation: Before using the R2OpenBugs package, you need to install it. You can install it from CRAN using the following R code:
install.packages("R2OpenBugs")

Before using R2OpenBugs, load the library in your R script:
library(R2OpenBugs)

If you haven't already installed the "readxl" package, be sure to install it from CRAN using the following command:
install.packages("readxl")

Load the readxl library in your R script: 
library(readxl)

Import the data from the excel file: Use the read_excel function to read the Excel file. Specify the file path as an argument. e.g., 
mCSPC_OS_doublet_ITT_final <- read_excel ("Base case/OS/data/mCSPC OS doublet ITT final.xlsx")

Running the Model:
Highlight the contents of the code (mCSPC_OS_doublet_ITT_final_FE) and run the model.

Results:
After running the model, a results excel file will be saved into the output subfolder of the specific analysis. 

You can also extract the posterior samples using the coda.samples() function, which returns a coda object that can be used to generate trace plots, obtain summary statistics, and perform other posterior analyses.

# Alternative method to load aggregate data using the RStudio GUI
Alternatively, data can be easily loaded using the "import Excel data into R" option using the RStudio GUI
Click on "File" then choose "Import Dataset"
From the dropdown menu that appears, select "From Excel...". This will open a file dialogue where you can navigate to and select your Excel file.
Browse your computer and select the data file. Once you've selected the file, click "Open."

Specify Import Options:
RStudio will open a dialog box that allows you to specify import options. The dataset file contains one sheet and the first row is already set as column names so no need to specify any options.

Click the "Import" button. RStudio will read the Excel file and load it into a data frame in the R session.

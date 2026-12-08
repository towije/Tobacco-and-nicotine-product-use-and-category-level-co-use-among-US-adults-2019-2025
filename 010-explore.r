# Import of raw NHIS Sample Adult files into RData; run from the project directory.
# 2019–2025: CSV files in data/ -> data/nhis1925.RData (objects d19–d25).
# 2004–2018: SPSS .sav files plus the 2015 Cancer Control Supplement (d15c)
#   -> data/nhis0418.RData (objects d04–d18, d15c).
# raw_dir: directory with raw NHIS files, one subdirectory per survey year.
library(data.table)

d19 <- fread("data/adult19.csv")
d20 <- fread("data/adult20.csv")
d21 <- fread("data/adult21.csv")
d22 <- fread("data/adult22.csv")
d23 <- fread("data/adult23.csv")
d24 <- fread("data/adult24.csv")
d25 <- fread("data/adult25.csv")

save(d19, d20, d21, d22, d23, d24, d25, file = "data/nhis1925.RData")

source("sav2rdatAllFac.R")

raw_dir <- "../../data/NHIS"

p04 <- file.path(raw_dir, "2004", "SAMADULT04.sav")
p05 <- file.path(raw_dir, "2005", "SAMADULT05.sav")
p06 <- file.path(raw_dir, "2006", "SAMADULT06.sav")
p07 <- file.path(raw_dir, "2007", "SAMADULT07.sav")
p08 <- file.path(raw_dir, "2008", "SAMADULT08.sav")
p09 <- file.path(raw_dir, "2009", "SAMADULT09.sav")
p10 <- file.path(raw_dir, "2010", "SAMADULT10.sav")
p11 <- file.path(raw_dir, "2011", "SAMADULT11.sav")
p12 <- file.path(raw_dir, "2012", "SAMADULT12.sav")
p13 <- file.path(raw_dir, "2013", "SAMADULT13.sav")
p14 <- file.path(raw_dir, "2014", "SAMADULT14.sav")
p15 <- file.path(raw_dir, "2015", "SAMADULT15.sav")
p16 <- file.path(raw_dir, "2016", "SAMADULT16.sav")
p17 <- file.path(raw_dir, "2017", "SAMADULT17.sav")
p18 <- file.path(raw_dir, "2018", "samadult18.sav")

# Keep the original numeric codes (no conversion to factors).
sav2rdat(p04, "d04", to_factor = FALSE)
sav2rdat(p05, "d05", to_factor = FALSE)
sav2rdat(p06, "d06", to_factor = FALSE)
sav2rdat(p07, "d07", to_factor = FALSE)
sav2rdat(p08, "d08", to_factor = FALSE)
sav2rdat(p09, "d09", to_factor = FALSE)
sav2rdat(p10, "d10", to_factor = FALSE)
sav2rdat(p11, "d11", to_factor = FALSE)
sav2rdat(p12, "d12", to_factor = FALSE)
sav2rdat(p13, "d13", to_factor = FALSE)
sav2rdat(p14, "d14", to_factor = FALSE)
sav2rdat(p15, "d15", to_factor = FALSE)
sav2rdat(p16, "d16", to_factor = FALSE)
sav2rdat(p17, "d17", to_factor = FALSE)
sav2rdat(p18, "d18", to_factor = FALSE)

# 2015 Cancer Control Supplement (cigars, pipes, e-cigarettes, smokeless tobacco).
d15c <- fread(file.path(raw_dir, "2015", "cancerxx.csv"))

save(
    d04,
    d05,
    d06,
    d07,
    d08,
    d09,
    d10,
    d11,
    d12,
    d13,
    d14,
    d15,
    d15c,
    d16,
    d17,
    d18,
    file = "data/nhis0418.RData"
)

load("data/nhis0418.RData")

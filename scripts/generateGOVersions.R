
dir <- "/storage/research/dduv/cbio-lg/user/eayar/archive/scpcorr/data/GO_versions/"
go_files <- list.files(dir)
go_files <- go_files[endsWith(go_files, ".txt")]

# Keep only files from after 2017
dates <- as.Date(substr(go_files, 1, 10), format = "%Y_%m_%d")
go_files <- go_files[dates >= as.Date("2017-01-01")]


for (i in 1:86) {
  df <- read.delim(paste0(dir, go_files[[i]]), header = FALSE)
  print(paste(i, unique(df[[1]])))
}


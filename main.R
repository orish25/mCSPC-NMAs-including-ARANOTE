# Single script to run all the analyses

folders <- list.dirs()
code_folders <- folders[basename(folders) == "code"]
code_scripts <- list.files(code_folders, full.names = TRUE)

for (script in code_scripts) {
  source(script)
}
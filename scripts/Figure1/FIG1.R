files <- c("FIG1A","FIG1B","FIG1C","FIG1D","FIG1E","FIG1F-H")
for (file in files) {
  source(file.path("scripts/Figure1",paste0(file,".R")),local=new.env(),encoding="UTF-8")
}

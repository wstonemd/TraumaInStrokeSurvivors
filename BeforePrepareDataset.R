# Pre-execution codes before running PrepareDataset.R
DriveLetter <-
  function(){
    sysname <- Sys.info()["sysname"]
    idx <- match(sysname, c("Windows", "Darwin", "Linux"))
    if (is.na(idx)) {
      stop("Unsupported OS: ", sysname,
           " (expected Windows, Darwin, or Linux)")
    }
    c("E:/", "~/", "/home/wstonemd/")[idx]
  }

datasource2004.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2021/"
      ))}
datasource2019.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2024/"
      ))}
datasource2025.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2025/"
      ))}

data.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/TraumaInStroke/"))}

# ---- Run logging ----------------------------------------------------
# Duplicated from BeforeAnalysis.R (same pattern as the path helpers
# above); keep the two copies in sync. See BeforeAnalysis.R for the
# full design notes (per-worker files, per-iteration heartbeats).
logs.loc<-
  function(){
    .loc<-paste0(data.loc(),"logs/")
    # Idempotent: dir.create() is a no-op when the directory exists.
    dir.create(.loc,showWarnings=FALSE,recursive=TRUE)
    return(.loc)}

# Append ONE timestamped line to `file`, flushed immediately.
# Safe for concurrent callers writing to DIFFERENT files.
LogLine<-
  function(file,...){
    .con<-file(file,open="at")
    on.exit(close(.con))
    writeLines(
      paste(
        format(Sys.time(),"%Y-%m-%d %H:%M:%S"),
        paste(c(...),collapse=" ")),
      con=.con)
    invisible(NULL)}

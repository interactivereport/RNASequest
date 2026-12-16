## Create the EApub package descriptors (eapub.manifest.json, metadata.json, payload.json)
## for a published RNASequest (EArun) result folder.
## strEA: the local EA result folder (where config.yml and the EArun outputs are)
## outDir: where the json files are written (default: the EA result folder)
eapubJsonVersion <- list(pipeline="RNASequest",pipelineVersion="1.0.0",schemaVersion="1.0.0")

## strConfig: the config file of the run (default: config.yml in the EA result folder)
createEApubJson <- function(config,sysConfig=NULL,strEA,outDir=strEA,strConfig=file.path(strEA,"config.yml")){
    message("creating EApub json files ...")
    strEA <- normalizePath(strEA)
    prj <- config[["prj_name"]]
    if(is.null(prj) || nchar(prj)==0) stop("prj_name is missing in config")
    eaId <- basename(strEA)
    hpcRoot <- ifelse(is.null(config[["output"]]) || nchar(config[["output"]])==0,strEA,config[["output"]])
    ## analysis (FASTR) information
    aInfo <- eapubAnalysisInfo(config,strEA)
    omicsId <- eapubFirst(config[["OmicsId"]],aInfo$omicsId)
    projectId <- eapubFirst(config[["FASTR_NGS_PROJECT_ID"]],aInfo$info[["FASTR_NGS_PROJECT_ID"]],prj)
    authorName <- eapubFirst(aInfo$info[["FASTR_USER_FULLNAME"]],config[["shinyOne_Data_Generated_By"]])
    authorEmail <- eapubFirst(aInfo$info[["FASTR_USER_EMAIL"]],config[["author_email"]])
    s3url <- eapubS3url(aInfo$s3,eaId)
    ## manifest -------
    ## each entry: path in the package (only the file name is recorded), description, local file, HPC path
    fList <- list()
    ## input files of the run (data/ folder)
    inputs <- c(prj_counts="Gene count matrix.",
                prj_effLength="Effective gene length matrix.",
                prj_TPM="Gene TPM matrix.",
                prj_seqQC="Sequencing QC metrics.",
                sample_meta="Sample metadata.",
                sample_factor="Sample metadata factor definitions.",
                gene_annotation="Gene annotation table.",
                comparison_file="Comparison definitions.")
    for(one in names(inputs)){
        strF <- config[[one]]
        if(is.null(strF) || length(strF)==0 || is.na(strF[1]) || nchar(strF[1])==0) next
        fList[[length(fList)+1]] <- eapubInputEntry(strF[1],inputs[one],hpcRoot,strEA)
    }
    ## the config of the run
    fList[[length(fList)+1]] <- c(paste0(prj,".config.yml"),"RNASequest configuration of the run, as uploaded.",
                                  strConfig,file.path(hpcRoot,basename(strConfig)))
    ## EArun outputs
    eaLog <- list.files(strEA,"^EArun\\.[0-9]+\\.log$")
    if(length(eaLog)>1) eaLog <- eaLog[order(file.mtime(file.path(strEA,eaLog)),decreasing=T)][1]
    if(length(eaLog)==0) eaLog <- "EArun.log"
    eaOut <- list(
        c(paste0(prj,".RData"),"QuickOmics data object (expression, DEG results and sample metadata)."),
        c(paste0(prj,"_network.RData"),"Gene co-expression network for QuickOmics."),
        c(paste0(prj,"_estCount.rds"),"Estimated gene count matrix."),
        c(paste0(prj,".csv"),"QuickOmics project information."),
        c("session.EArun","R session information of the EArun step."),
        c(eaLog,"Log of the EArun step."))
    for(one in eaOut) fList[[length(fList)+1]] <- c(one,file.path(strEA,one[1]),file.path(hpcRoot,one[1]))
    files <- list()
    for(one in fList){
        if(!file.exists(one[3])){
            message("\tWarning: ",one[1]," (",one[3],") is missing and not added to the manifest")
            next
        }
        files[[length(files)+1]] <- list(name=basename(one[1]),
                                         size=file.size(one[3]),
                                         description=unname(one[2]),
                                         md5=unname(tools::md5sum(one[3])),
                                         hpcPath=one[4])
    }
    manifest <- c(eapubJsonVersion[c("pipeline","pipelineVersion")],list(files=files))
    ## metadata -------
    metadata <- list(dateCreated=eapubDateCreated(eaId,strEA),
                     datePublished=eapubTime(Sys.time()),
                     description=paste0("Output of RNASequest ",eaId," for project(s) ",projectId,"."),
                     keywords=I(unique(c("NGS","RNASequest",projectId))),
                     metadataScore=1.0,
                     packageName=paste0("eapub/",eaId),
                     packageType="eapub",
                     schemaVersion=eapubJsonVersion$schemaVersion,
                     url=s3url,
                     about=I(if(is.null(omicsId)) character() else paste0("analysis/",omicsId)),
                     creator=I(if(is.null(authorName)) character() else authorName),
                     eapubId=eaId,
                     omicsId=omicsId,
                     projectId=I(projectId))
    metadata <- metadata[!sapply(metadata,is.null)]
    ## payload -------
    author <- list(name=authorName,email=authorEmail)
    author <- author[!sapply(author,is.null)]
    pMeta <- list(eaId=eaId,omicsId=omicsId,projectId=projectId)
    pMeta <- pMeta[!sapply(pMeta,is.null)]
    if(length(author)>0) pMeta$author <- author
    payload <- list(packageType="eapub",
                    manifest=if(is.null(s3url)) NULL else paste0(s3url,"eapub.manifest.json"),
                    metadata=pMeta)
    payload <- payload[!sapply(payload,is.null)]
    ## missing information warning
    for(one in c("omicsId","authorName","authorEmail","s3url")){
        if(is.null(get(one))) message("\tWarning: ",one," is not available for the EApub json files")
    }
    ## write -------
    dir.create(outDir,showWarnings=F,recursive=T)
    strOut <- file.path(outDir,c("eapub.manifest.json","metadata.json","payload.json"))
    eapubWriteJson(manifest,strOut[1])
    eapubWriteJson(metadata,strOut[2])
    eapubWriteJson(payload,strOut[3])
    message("\tEApub json files are created in ",outDir)
    return(invisible(strOut))
}
eapubInputEntry <- function(strF,desc,hpcRoot,strEA){
    # an input file under the EA result folder keeps its relative path (e.g. data/count.tsv);
    # the configured (HPC) path is mapped to the local EA result folder when it is not accessible here
    hpcRoot <- sub("/+$","",hpcRoot)
    if(startsWith(strF,paste0(hpcRoot,"/"))){
        path <- substring(strF,nchar(hpcRoot)+2)
        strLocal <- ifelse(file.exists(strF),strF,file.path(strEA,path))
    }else{
        path <- file.path("data",basename(strF))
        strLocal <- strF
    }
    return(c(path,desc,strLocal,strF))
}
eapubFirst <- function(...){
    # the first non-empty value
    for(one in list(...)){
        if(!is.null(one) && length(one)>0 && !is.na(one[1]) && nchar(as.character(one[1]))>0) return(as.character(one[1]))
    }
    return(NULL)
}
eapubAnalysisInfo <- function(config,strEA){
    # locate and read the FASTR analysis file (analysis-<OmicsId>) in the data folder
    strDirs <- unique(c(config[["data_folder"]],dirname(strEA)))
    strDirs <- strDirs[!is.na(strDirs) & nchar(strDirs)>0 & dir.exists(strDirs)]
    strF <- NULL
    for(one in strDirs){
        if(!is.null(config[["OmicsId"]]) && file.exists(f <- file.path(one,paste0("analysis-",config[["OmicsId"]])))){
            strF <- f
            break
        }
        f <- list.files(one,"^analysis-",full.names=T)
        f <- f[!dir.exists(f)]
        if(length(f)==1){
            strF <- f
            break
        }
    }
    if(is.null(strF)){
        message("\tWarning: no 'analysis-<OmicsId>' file found for the EApub json files")
        return(list())
    }
    aLines <- readLines(strF,warn=F)
    info <- tryCatch({
        a <- yaml::yaml.load(paste(grep("^[A-Z][A-Z0-9_]*: ",aLines,value=T),collapse="\n"))
        if(!is.null(a$properties)) a$properties else a
    },error=function(e) list())
    s3 <- grep("^s3://",aLines,value=T)
    s3 <- if(length(s3)==0) NULL else sub(":[^:]*$","",s3[1])
    return(list(info=info,s3=s3,
                omicsId=sub("\\..*$","",sub("^analysis-","",basename(strF)))))
}
eapubS3url <- function(s3,eaId){
    # the EA result S3 folder: next to the FASTR analysis output
    if(!is.null(s3) && grepl("/data/analyses/",s3)) return(paste0(dirname(s3),"/",eaId,"/"))
    return(NULL)
}
eapubDateCreated <- function(eaId,strEA){
    # EA<YYYYMMDD>_<n>, otherwise the time EArun finished
    d <- as.Date(sub("^EA([0-9]{8}).*$","\\1",eaId),format="%Y%m%d")
    if(!is.na(d)) return(format(d,"%Y-%m-%dT00:00:00.000000Z"))
    strF <- file.path(strEA,"session.EArun")
    return(eapubTime(file.mtime(ifelse(file.exists(strF),strF,strEA))))
}
eapubTime <- function(t){
    return(format(as.POSIXct(t),"%Y-%m-%dT%H:%M:%OS6Z",tz="UTC"))
}
eapubWriteJson <- function(x,strF){
    js <- jsonlite::toJSON(x,auto_unbox=T,pretty=T,digits=NA,null="null")
    js <- sub('"metadataScore": 1,','"metadataScore": 1.0,',js,fixed=T)
    cat(js,"\n",sep="",file=strF)
}

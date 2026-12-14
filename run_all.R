#!/usr/bin/env Rscript
if(!file.exists('workflow/Dataset_Manifest.csv'))stop('Run from package root')
Sys.setenv(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
args=commandArgs(trailingOnly=TRUE); py=Sys.getenv('PYTHON','python'); rs=file.path(R.home('bin'),'Rscript')
log='workflow/Computational_Execution_Log.txt'; if(file.exists(log))unlink(log)
record=function(x){cat(x,'\n',file=log,append=TRUE);cat(x,'\n')}
run=function(exe,arg,dir='.'){start=Sys.time();record(paste(format(start,tz='UTC'), 'UTC START',dir,exe,paste(arg,collapse=' '))); old=getwd();setwd(dir);out=tryCatch(system2(exe,shQuote(arg),stdout=TRUE,stderr=TRUE,env=if(identical(exe,py)) "LD_LIBRARY_PATH= " else character()),finally=setwd(old));write(out,file=log,append=TRUE);status=attr(out,'status');if(is.null(status))status=0L;record(paste(format(Sys.time(),tz='UTC'),'UTC EXIT',status,'elapsed_seconds',round(as.numeric(difftime(Sys.time(),start,units='secs')),2)));if(status!=0)stop(paste(out,collapse='\n'))}
record(paste('R:',R.version.string))
if(!('--skip-download' %in% args))run(py,'workflow/acquire.py')
run(py,'workflow/check_samples.py');run(py,'manifest.py','reconstruction');run(rs,'analyze.R','reconstruction');run(rs,'phase4/normalization.R');run(py,'evaluate.py','phase3');run(py,'workflow/verify_resistrace.py');run(py,'workflow/beat_attrition.py');run(py,'phase4/audit.py');run(py,'phase5b/sensitivity.py');run(py,'live_final/cv.py');run(py,'live_final/biology.py');run(rs,'workflow/full_null_seeded.R');run(py,'workflow/verify_results.py');run(py,'workflow/figures.py');run(py,'workflow/tables.py');record('WORKFLOW FINISHED')

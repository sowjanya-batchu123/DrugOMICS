## Copyright 2016 Irene Epifanio


## This program is free software: you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.

## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.

## You should have received a copy of the GNU General Public License
## along with this program.  If not, see <http://www.gnu.org/licenses/>.


library(FNN) #for the function knn.

intpm<-function(ri,PM){
(t(ri)%*%PM%*%ri)}

norm2.Fnormfn <- function(m, PM) {


  return(sum(apply(m,2,intpm, PM=PM)))  
}

FstepArchetypoids <- function(i,nearest,data,ArchObj,sequ,aux,PM){


  
  N = dim(data)[1]
  
  if(sequ){
   ai <- bestModel(ArchObj[[i]])
  }else{
   ai <- bestModel(ArchObj[[i-aux]])  
  }
  
  if(is.null(parameters(ai))){
    stop("No archetypes computed")  
  }
  
    
  if(nearest){
  
    	dime=dim(parameters(ai))
  	ar=parameters(ai)
  	R=matrix(0,nrow=dime[1], ncol=N)
  	for(di in 1:dime[1]){ #dime[1] is the number of archetypes
  
  		#Raux=matrix(ar[di,],byrow=T,nrow=N,ncol=dime[2])-data
  Raux=matrix(ar[di,],byrow=F,ncol=N,nrow=dime[2])-t(data)
  
  
  
  		
  R[di,]= apply(Raux,2,intpm, PM=PM)

    	}

  ini_arch <- apply(R, 1, which.min)

 
    
    if( any(duplicated(ini_arch)) == TRUE){ #for very rare ocasions, it can be improved
     # ini_arch=unique(ini_arch)      

	 k=1
       neig=apply(R, 1, rank)     
      indices1 <- neig[1,]
      ini_arch <- indices1[,k]
      
      while(any(duplicated(ini_arch))){
        k=k+1  
       
        indicesk <- neig[k,]
               
        dupl <- anyDuplicated(indices1)
        ini_arch <- c(indices1[-dupl],indicesk[dupl])
       
      }
    }
    
  }else{
    ini_arch <- apply(coef(ai, "alphas"), 2, which.max) 
  }
  
  res <- FrealArchetypes(data, huge = 200, i, ini_arch,PM) #as.vector(ini_arch)
  cat("Done!") 
  return(list(res[[1]],res[[2]],ini_arch))
}




stepFArchetypoidsn <- function (data, k, norep=3,PM){
  mycall <- match.call()
  as <- list()
  for (i in 1:length(k)) {
    as[[i]] <- list()
    class(as[[i]]) <- "repArchetypoids"
    lass <- FstepArchetypesMod(data,k[i],verbose=FALSE,nrep=norep,PM=PM,saveHistory=F) 
          as[[i]]<- FstepArchetypoids(k[i],TRUE,data,lass,FALSE,k[i]-1,PM)
     
      
    
  }
  return(structure(as, class = "stepArchetypoids", call = mycall))
}

screeplot.stepArchetypoids <- function(as,nar=NULL){
xx=c()
l=length(as)

for (i in 1:l){
xx[i]=as[[i]][[2]]
}
if (is.null(nar)){
plot(1:l,xx,type='b',xlab='Archetypoids', ylab='RSS')}
else{
plot(nar,xx,type='b',xlab='Archetypoids', ylab='RSS')}
}


stepFArchetypoidsw <- function (data, k, norep=3,PM){
  mycall <- match.call()
  as <- list()
  for (i in 1:length(k)) {
    as[[i]] <- list()
    class(as[[i]]) <- "repArchetypoids"
    lass <- FstepArchetypesMod(data,k[i],verbose=FALSE,nrep=norep,PM=PM,saveHistory=F) 
          as[[i]]<- FstepArchetypoids(k[i],FALSE,data,lass,FALSE,k[i]-1,PM)
     
      
    
  }
  return(structure(as, class = "stepArchetypoids", call = mycall))
}


stepFArchetypoidsb <- function (data, k, norep=3,PM){
  mycall <- match.call()
  as <- list()
  for (i in 1:length(k)) {
    as[[i]] <- list()
    class(as[[i]]) <- "repArchetypoids"
    lass <- FstepArchetypesMod(data,k[i],verbose=FALSE,nrep=norep,PM=PM,saveHistory=F) 
    ai <- bestModel(lass[[1]]) #archetypes
    ini_arch=c()
 for (j in 1:k[i]){
 ini_arch[j]=which.max(ai$betas[j,])
 }
 
as[[i]] <- FrealArchetypes(data,huge = 200, k[i], ini_arch,PM) #which beta archetypoid
      
  }
  return(structure(as, class = "stepArchetypoids", call = mycall))
}

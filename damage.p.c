#include<stdio.h>
#include<stdlib.h>
#include<stdbool.h>
#include<math.h>
#include<malloc.h>

const int           xL =128;
const int           coord = 4;
const int           nSamples =1000;
const double        hc = 0.50;
const long          iDum = 999991;
#define liveHull  -3
#define MarkHull  -2
//definitions for ran2() only
#define IM1 2147483563
#define IM2 2147483399
#define AM (1.0/IM1)
#define IMM1 (IM1-1)
#define IA1 40014
#define IA2 40692
#define IQ1 53668
#define IQ2 52774
#define IR1 12211  
#define IR2 3791
#define NTAB 32
#define NDIV (1+IMM1/NTAB)
#define EPS 1.2e-7
#define RNMX (1.0-EPS)
//-------------------------

int *arrayInt1D(int m,int init);
int **arrayInt2D(int m,int n,int init);
double *arrayDub1D(int m, double init);
double **arrayDub2D(int m,int n,double init);
void freeInt2D(int **A, int m);
void freeDub2D(double **A, int m);
void epsSnapshot(FILE *FPC);
float ran2(long *idum);

int main(){
    int iM, jM, kM, cM, uM, iR, iS, nSites, nClst, maxcluster, maxperimeter, S_ns, S2_ns, V;
    int nB1, nB2, nBT, iRoot,nP, iNew,count,xSize,ySize;
    int xMax,xMin,yMax,yMin;
    double rA,*fibermet;
    double Pspan;
    long iSeed;
    int *siteStat, *xV, *yV, *nList,*xC,*yC,*perimeter, *visited, *presiteStat, *perimeter_check;
    double *rC, *gC, *bC, *nnclst, *mmaxcluster, *mmaxperimeter, *mmin, *Span_p, *Aavg_S2, *Aavg_S;
    int **sNeighbor , **nclst_samples, **maxcluster_samples, **maxperimeter_samples, **Span_prob, **AverageClst_size, **Average_Sns;
    double **min_samples;
    FILE *FPL, *fp1, *fp2;
    unsigned char FNAME[2550000];
    
    nSites = xL*xL;
    iSeed = -iDum;
    
    // Arrays
    xV        = arrayInt1D(coord,0);
    yV        = arrayInt1D(coord,0);
    xC        = arrayInt1D(nSites,0);
    yC        = arrayInt1D(nSites,0);
    siteStat  = arrayInt1D(nSites,-1);
    mmin      = arrayDub1D(nSites,0.0);
    nnclst    = arrayDub1D(nSites,0.0);
    mmaxcluster = arrayDub1D(nSites,0.0);
    mmaxperimeter = arrayDub1D(nSites,0.0);
    Span_p        = arrayDub1D(nSites,0.0);
    Aavg_S2       = arrayDub1D(nSites,0.0);
    Aavg_S        = arrayDub1D(nSites,0.0);
    perimeter_check = arrayInt1D(nSites,-1);
    nclst_samples = arrayInt2D(nSites,nSamples,0);
    maxcluster_samples = arrayInt2D(nSites,nSamples,0);
    maxperimeter_samples = arrayInt2D(nSites,nSamples,0);
    Span_prob    = arrayInt2D(nSites,nSamples,0);
    AverageClst_size = arrayInt2D(nSites,nSamples,0);
    Average_Sns  = arrayInt2D(nSites,nSamples,0);
    min_samples  = arrayDub2D(nSites,nSamples,0.0);
    presiteStat  = arrayInt1D(nSites,-1);
    fibermet  = arrayDub1D(nSites,-1.0);
    perimeter = arrayInt1D(nSites,-1);
    visited   = arrayInt1D(nSites,-1);
    nList     = arrayInt1D(nSites,0);
    sNeighbor = arrayInt2D(nSites,coord,0);
    rC        = arrayDub1D(nSites,0.0);
    gC        = arrayDub1D(nSites,0.0);
    bC        = arrayDub1D(nSites,0.0);
    
   
   
    // Colors for EPS
    for (iM=0; iM<nSites; iM++) {
        rC[iM] = 0.1 + 0.8*ran2(&iSeed);
        gC[iM] = 0.1 + 0.7*ran2(&iSeed);
        bC[iM] = 0.1 + 0.8*ran2(&iSeed);
    }
    
    // Vectors
    xV[0] =-1; xV[1] = 0; xV[2]= 1; xV[3]= 0;
    yV[0] = 0; yV[1] = 1; yV[2]= 0; yV[3]=-1;

    // Neighbors
    for(iM=0; iM<nSites; iM++){
	sNeighbor[iM][0] = iM - 1;
	sNeighbor[iM][1] = iM + xL;
	sNeighbor[iM][2] = iM + 1;
	sNeighbor[iM][3] = iM - xL;
	if(iM%xL == 0)         sNeighbor[iM][0] += xL;
	if(iM > (nSites-xL-1)) sNeighbor[iM][1] -= nSites;
	if((iM+1)%xL == 0)     sNeighbor[iM][2] -= xL;
	if(iM<xL)  	       sNeighbor[iM][3] += nSites;	
    }
    
  for(int nsamples =1; nsamples <= nSamples ;nsamples++){       //Samples
     
     for(int oM=0;oM<nSites;oM++){
        fibermet[oM]=-1.0;
        visited[oM]=-1;
        perimeter[oM]=-1;
        siteStat[oM]=-1;
        presiteStat[oM]=-1;
     }
   
  
    // Occupations
    for(iM=0; iM<xL; iM++){
	for(jM=0; jM<xL; jM++){
	    kM = jM + iM*xL;
	    rA = ran2(&iSeed);
	    fibermet[kM] = rA;
	    
	}
    }
   /* for(kM=0;kM<nSites;kM++){
        printf("%lf %d \n", fibermet[kM], kM );
    }*/
    
    
  
     for(uM=0;uM<nSites;uM++){          // // time step 
       
    
      maxcluster =1;
      maxperimeter =0; 
      for(iM=0;iM<nSites;iM++){
         siteStat[iM]=-1;                 // reset the siteStat array
      }                                         
      
      double min=9999.0;
      int l;                  
      for(iM=0;iM<nSites;iM++){ 
           if(fibermet[iM]<=hc && fibermet[iM]<min ){
	      min=fibermet[iM];                                   // find the minimum
	      l=iM;
           } 
      }
      //if(min>hc) break;
      min_samples[uM][nsamples]=min;
     
      presiteStat[l]=0;
      for(iM=0;iM<nSites;iM++){                     // put the previous siteStat information
         siteStat[iM]=presiteStat[iM];
      }
      siteStat[l]=0;
     
        
   
      //siteStat[l]=0;               // Make the minimum index zero
      
      for(iM=0;iM<nSites;iM++){
         perimeter[iM]=-1;                              // Reset 
        
      }
     
      nClst = 0;
      count=0;
      xSize=0;
      ySize=0;
      S_ns=0;
      S2_ns=0;
      V=0;
      
      for (iR=0; iR<nSites; iR++) {
           
	if (siteStat[iR] == 0) {
	    xMax=xC[iR]; xMin=xC[iR]; yMax=yC[iR]; yMin=yC[iR];	  
	
	    nB1 = 0; nB2 = 1; nP=0; nBT = 1; nClst ++; 
	    nList[nB1] = iR;
	    siteStat[iR] = nClst;
	  
	    while (nB1 < nB2) {
	       
		for (iM=nB1; iM<nB2; iM++) {
		    iRoot = nList[iM];
		    for (jM=0; jM<coord; jM++) {
			iNew = sNeighbor[iRoot][jM];
			if (siteStat[iNew] == 0) {
			    siteStat[iNew] = nClst;
			    nList[nBT] = iNew;
			    xC[iNew]=xC[iRoot]+xV[jM];
		            yC[iNew]=yC[iRoot]+yV[jM];
		            if(xMin>xC[iNew]){
		              xMin=xC[iNew];
		            }
		            if(yMin>yC[iNew]){
		              yMin=yC[iNew];
		            }
		            if(xMax<xC[iNew]){
		              xMax=xC[iNew];
		    
		            }
		            if(yMax<yC[iNew]){
		              yMax=yC[iNew];
		            }
			    nBT ++;
			    if(nBT>maxcluster) maxcluster=nBT;
			  
			 }
			
			
			  if(siteStat[iNew]==-1){
			    perimeter[nP]=iNew;
			    siteStat[iNew]=MarkHull;
			    nP++;
			    if(nP>maxperimeter) maxperimeter=nP;
		         } 
		         
		       
		      }   
		         
		 }
	 	 nB1 = nB2; nB2 = nBT;
	
	     }
	      xSize=xMax-xMin+1;
              ySize=yMax-yMin+1;
              
              
              if(xSize<xL && ySize<xL){
                 S_ns +=nBT;
                 S2_ns +=pow(nBT,2);
              }
              
	      
	      if(xSize>=xL ||  ySize>=xL){
	         
	          count=1;                      // check the spanning cluster
	         
	      }   
	      
	     
	     
	
	   
           
            
                                                              // subtracting from perimeter sites
                 if(siteStat[l]==nClst){
                   for(iM=0;iM<nP;iM++){                                 
                     fibermet[perimeter[iM]]-=fibermet[l]/(nP);
                        
                   }                                             
                }                                                                                         
       
             for(int wM=0;wM<nP;wM++){
                 siteStat[perimeter[wM]]=-1;
              
             }
              
           
           }
          
       
      }
     
      AverageClst_size[uM][nsamples] = S2_ns;
      Average_Sns[uM][nsamples] = S_ns;
      Span_prob[uM][nsamples] = count; 
      nclst_samples[uM][nsamples] =nClst;
      maxcluster_samples[uM][nsamples] =maxcluster;
      maxperimeter_samples[uM][nsamples] =maxperimeter;
      
 
   
   fibermet[l]=2.0;
   }
  // printf("%d \n", nsamples);
 
  }
  for(int sM=0;sM<nSites;sM++){
      double avg_clst = 0.0, avg_maxcluster= 0.0, avg_maxperimeter = 0.0, avg_min = 0.0, avg_Span_prob = 0.0, avg_S2_ns = 0.0, avg_S_ns = 0.0;
      for(int xM =1;xM <= nSamples;xM++){
         avg_clst +=nclst_samples[sM][xM];
         avg_maxcluster += maxcluster_samples[sM][xM];
         avg_maxperimeter += maxperimeter_samples[sM][xM];
         avg_min += min_samples[sM][xM];
         avg_Span_prob += Span_prob[sM][xM];
         avg_S2_ns += AverageClst_size[sM][xM];
         avg_S_ns += Average_Sns[sM][xM];
      }
      avg_clst /= nSamples;
      avg_maxcluster /= nSamples;
      avg_maxperimeter /= nSamples;
      avg_min /= nSamples;
      avg_Span_prob /= nSamples;
      avg_S2_ns /= nSamples;
      avg_S_ns /= nSamples;
      
      nnclst[sM] = avg_clst;
      mmaxcluster[sM]=avg_maxcluster;
      mmaxperimeter[sM]= avg_maxperimeter;
      mmin[sM]= avg_min;
      Span_p[sM]= avg_Span_prob;
      Aavg_S2[sM] = avg_S2_ns;
      Aavg_S[sM] = avg_S_ns;
      
  }
  
   sprintf(FNAME,"al4.dat");
   fp1 =fopen(FNAME,"w");
   for(int i=0;i< nSites; i++){
     fprintf(fp1,"%lf \t %lf \t %lf \t %lf \t %lf \t %lf \t %lf \t %d \n", mmin[i], nnclst[i], mmaxcluster[i], mmaxperimeter[i], Span_p[i], Aavg_S2[i], Aavg_S[i], i);
   }
    
    // Drawing clusters
     sprintf(FNAME,"Snap_L%04d_p%.4f_u%04d.eps",xL,hc,uM);
    sprintf(FNAME,"Snap_L%04d_p%.4f.eps",xL,hc);
    FPL = fopen(FNAME,"w");
    epsSnapshot(FPL);
    for(iM=0; iM<xL; iM++){
	for(jM=0; jM<xL; jM++){
	    kM = jM + xL*iM;
	    iR = siteStat[kM];////////
	  
	    if (iR>0) fprintf(FPL,"%.2f %.2f %.2f %d %d E\n", rC[iR], gC[iR], bC[iR], iM, jM);
	    
	    else      fprintf(FPL,"%d %d D\n",iM,jM);
	    
	}
    }
    fprintf(FPL,"showpage\n");
    fclose(FPL);
  
  
}


// Functions
void epsSnapshot(FILE *FPC) {
    int eScl=20;
    fprintf(FPC,"%%!PS-Adobe-2.0\n");
    fprintf(FPC,"%%Title: Percolation\n");
    fprintf(FPC,"%%%%BoundingBox: %d %d %d %d\n", -eScl, -eScl, xL*eScl+1, xL*eScl+1);
    fprintf(FPC,"%%Pages: 1\n");
    fprintf(FPC,"%%EndComments\n");
    fprintf(FPC,"%%Page: 1 1\n");
    fprintf(FPC," .2 setflat\n");
    fprintf(FPC," /C{newpath 0.40 0 360 arc 0.1 setgray fill}def\n");
    fprintf(FPC," /D{newpath 0.05 0 360 arc 0.1 setgray fill}def\n");
    fprintf(FPC," /E{newpath 0.40 0 360 arc setrgbcolor fill}def\n");    
    fprintf(FPC," 0 0 translate\n");
    fprintf(FPC," %d %d scale 0.2 setlinewidth\n",eScl,eScl);
}


int *arrayInt1D(int m,int init) {
    int i;
    int *A;
    A = malloc(m*sizeof(int));
    for(i=0; i<m; i++)
	A[i] = init;
    return A;
}

int **arrayInt2D(int m,int n,int init) {
    int i, j;
    int **A;
    A = malloc(m*sizeof(int *));
    for(i=0; i<m; i++) {
	A[i] = malloc(n*sizeof(int));
	for(j=0; j<n; j++)
	    A[i][j] = init;
    }
    return A;
}

double *arrayDub1D(int m, double init) {
    int i;
    double *A;
    A = malloc(m*sizeof(double));
    for(i=0; i<m; i++)
	A[i] = init;
    return A;
}

double **arrayDub2D(int m,int n,double init) {
    int i, j;
    double **A;
    A = malloc(m*sizeof(double *));
    for(i=0; i<m; i++) {
	A[i] = malloc(n*sizeof(double));
	for(j=0; j<n; j++)
	    A[i][j] = init;
    }
    return A;
}

void freeInt2D(int **A, int m) {
    int i;
    for (i=0; i<m; i++)
	free(A[i]);
    free(A);
}

void freeDub2D(double **A, int m) {
    int i;
    for (i=0; i<m; i++)
	free(A[i]);
    free(A);
}

// random number generator ran2() from numerical recipes
float ran2(long *idum) {
    int j;
    long k;
    static long idum2=123456789;
    static long iy=0;
    static long iv[NTAB];
    float temp;
    if (*idum <= 0) {
	if (-(*idum)<1) *idum = 1;
	else *idum = -(*idum);
	idum2=(*idum);
	for (j=NTAB+7;j>=0;j--) {
	    k=(*idum)/IQ1;
	    *idum = IA1*(*idum-k*IQ1)-k*IR1;
	    if (*idum < 0) *idum += IM1;
	    if (j < NTAB) iv[j] = *idum;
	}
	iy=iv[0];
    }
    k=(*idum)/IQ1;
    *idum=IA1*(*idum-k*IQ1)-k*IR1;
    if (*idum < 0) *idum += IM1;
    k=idum2/IQ2;
    idum2=IA2*(idum2-k*IQ2)-k*IR2;
    if (idum2 < 0) idum2 += IM2;
    j=iy/NDIV;
    iy=iv[j]-idum2;
    iv[j] = *idum;
    if (iy < 1) iy += IMM1;
    if ((temp=AM*iy) > RNMX) return RNMX;
    else return temp;
}

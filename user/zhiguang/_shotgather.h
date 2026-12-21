/* Send one shot record per rank to rank 0 and write them in shot order */
#ifndef SHOTGATHER_H
#define SHOTGATHER_H

#include <rsf.h>
#include <mpi.h>

#define SHOTGATHER_CHUNK ((size_t)1<<28)
#define SHOTGATHER_TAG 0

static inline void shot_gather_write_raw(float *dd, size_t count, int iturn, int numprocs, int ns, int cpuid, sf_file Fdat, bool cmplx)
/* Round iturn holds shots iturn*numprocs .. iturn*numprocs+numprocs-1, one per rank.
   Ranks past the last shot send nothing. Rank 0 holds one record at a time and
   messages are chunked so that the MPI int count cannot overflow. */
{
	float *buf=NULL;
	size_t off, len, nfloat=cmplx? 2*count: count;
	int r;
	MPI_Status status;

	if(cpuid==0){
		if(cmplx) sf_complexwrite((sf_complex*)dd, count, Fdat);
		else sf_floatwrite(dd, count, Fdat);
		for(r=1; r<numprocs; r++){
			if(iturn*numprocs+r>=ns) break;
			if(buf==NULL) buf=sf_floatalloc(nfloat);
			for(off=0; off<nfloat; off+=len){
				len=nfloat-off<SHOTGATHER_CHUNK? nfloat-off: SHOTGATHER_CHUNK;
				MPI_Recv(buf+off, (int)len, MPI_FLOAT, r, SHOTGATHER_TAG, MPI_COMM_WORLD, &status);
			}
			if(cmplx) sf_complexwrite((sf_complex*)buf, count, Fdat);
			else sf_floatwrite(buf, count, Fdat);
		}
		if(buf!=NULL) free(buf);
	}else if(iturn*numprocs+cpuid<ns){
		for(off=0; off<nfloat; off+=len){
			len=nfloat-off<SHOTGATHER_CHUNK? nfloat-off: SHOTGATHER_CHUNK;
			MPI_Send(dd+off, (int)len, MPI_FLOAT, 0, SHOTGATHER_TAG, MPI_COMM_WORLD);
		}
	}
}

static inline void shot_gather_begin(void)
/* Every rank opens the output header with truncation in sf_output, and rank 0 flushes it at its first write; the barrier keeps a late rank from truncating it. */
{
	MPI_Barrier(MPI_COMM_WORLD);
}

static inline void shot_gather_write(float *dd, size_t count, int iturn, int numprocs, int ns, int cpuid, sf_file Fdat)
{
	shot_gather_write_raw(dd, count, iturn, numprocs, ns, cpuid, Fdat, false);
}

static inline void shot_gather_write_complex(sf_complex *dd, size_t count, int iturn, int numprocs, int ns, int cpuid, sf_file Fdat)
{
	shot_gather_write_raw((float*)dd, count, iturn, numprocs, ns, cpuid, Fdat, true);
}

#endif

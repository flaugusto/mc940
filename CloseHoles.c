#include "ift.h"

iftSet *ImageBorder(iftImage *img)
{
  iftAdjRel *A = iftCircular(1.0);
  iftSet *S    = NULL;

  for (int p=0; p < img->n; p++) {
    iftVoxel u = iftGetVoxelCoord(img,p);
    for (int i=1; i < A->n; i++){
      iftVoxel v = iftGetAdjacentVoxel(A, u, i);
      if (!iftValidVoxel(img,v)){
	iftInsertSet(&S,p);
	break;
      }
    }
  }

  iftDestroyAdjRel(&A);
  return(S);
}


iftImage *CloseHoles(iftImage *img)
{
  iftImage *cost = iftCreateImage(img->xsize,img->ysize,img->zsize);
  iftGQueue *Q   = iftCreateGQueue(iftMaximumValue(img)+1, img->n, cost->val);
  iftSet *S      = ImageBorder(img);
  iftAdjRel *A   = iftCircular(1.0);

  iftSetImage(cost, IFT_INFINITY_INT);
  while (S != NULL){
    int p = iftRemoveSet(&S);
    cost->val[p]=img->val[p];
    iftInsertGQueue(&Q,p);
  }

  while (!iftEmptyGQueue(Q)){
    int p = iftRemoveGQueue(Q);
    iftVoxel u = iftGetVoxelCoord(img,p);
    
    for (int i=1; i < A->n; i++){
      iftVoxel v = iftGetAdjacentVoxel(A, u, i);
      if (iftValidVoxel(img,v)){
	int q = iftGetVoxelIndex(img,v);
	if (Q->L.elem[q].color == IFT_WHITE){ 
	  cost->val[q] = iftMax(cost->val[p],img->val[q]);
	  iftInsertGQueue(&Q,q);
	/* if (Q->L.elem[q].color != IFT_BLACK){ */
	/*   int tmp = iftMax(cost->val[p],img->val[q]); */
	/*   if (tmp < cost->val[q]){ */
	/*     if (Q->L.elem[q].color == IFT_GRAY) */
	/*       iftRemoveGQueueElem(Q,q); */
	/*     cost->val[q] = tmp; */
	/*     iftInsertGQueue(&Q,q); */
	/*   } */
	}
      }
    }
  }

  iftDestroyAdjRel(&A);
  iftDestroySet(&S);
  iftDestroyGQueue(&Q);

  return(cost);
}


int main(int argc, const char *argv[]) {


  if (argc != 3){
    printf("uso: %s P1 P2\n", argv[0]);
    printf("P1: imagem de entrada\n");
    printf("P2: image de saida\n");
    exit(-1);
  }

  iftImage *img = iftReadImageByExt(argv[1]);
  iftImage *rec = CloseHoles(img);

  iftWriteImageByExt(rec, argv[2]);

  iftDestroyImage(&img);
  iftDestroyImage(&rec);

    return 0;
}






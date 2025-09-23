#include "ift.h"

iftImage *Watershed(iftMImage *img, iftAdjRel *A, iftLabeledSet *S)
{
  iftImage *basins = iftMImageBasins(img,A);
  iftImage *cost   = NULL, *label = NULL;
  iftGQueue     *Q = NULL;
  int i, p, q, tmp;
  iftVoxel    u, v;
  iftLabeledSet *seeds = S;

  // Initialization
  cost  = iftCreateImage(basins->xsize, basins->ysize, basins->zsize);
  label = iftCreateImage(basins->xsize, basins->ysize, basins->zsize);
  Q     = iftCreateGQueue(iftMaximumValue(basins) + 1, basins->n, cost->val);

  for (p = 0; p < basins->n; p++)
  {
    cost->val[p] = IFT_INFINITY_INT;
  }

  
  while (seeds != NULL)
  {
    p = seeds->elem;
    label->val[p] = seeds->label;
    cost->val[p]  = 0;
    iftInsertGQueue(&Q, p);
    seeds = seeds->next;
  }

  while (!iftEmptyGQueue(Q))
  {
    p = iftRemoveGQueue(Q);
    u = iftGetVoxelCoord(basins, p);

    for (i = 1; i < A->n; i++)
    {
      v = iftGetAdjacentVoxel(A, u, i);

      if (iftValidVoxel(basins, v))
      {
        q = iftGetVoxelIndex(basins, v);
        if (cost->val[q] > cost->val[p])
        {
          tmp = iftMax(cost->val[p], basins->val[q]);
          if (tmp < cost->val[q]) {
            label->val[q] = label->val[p];
            cost->val[q]  = tmp;
            iftInsertGQueue(&Q, q);
          }
        }
      }
    }
  }
  
  iftDestroyGQueue(&Q);
  iftDestroyImage(&cost);

  return(label);
}

  
int main(int argc, char *argv[])
{
  if (argc!=4){
    printf("Usage: %s <P1> <P2> <P3>\n",argv[0]);
    printf("P1: imagem original\n");
    printf("P2: arquivo de sementes\n");
    printf("P3: imagem de rótulos de saída\n");
    exit(0);
  }

  iftImage  *aux       = iftReadImageByExt(argv[1]);  
  iftMImage *img;

  if (iftIsColorImage(aux)){
    img = iftImageToMImage(aux,LAB_CSPACE);
  } else {
    img = iftImageToMImage(aux,GRAY_CSPACE);
  }
  iftLabeledSet *S     = iftReadSeeds(aux, argv[2]);
  iftAdjRel *A         = iftCircular(1.0);  
  iftImage *label      = Watershed(img,A,S);

  iftWriteImageByExt(label,argv[3]);
  
  iftDestroyImage(&aux);  
  iftDestroyMImage(&img);
  iftDestroyAdjRel(&A);
  iftDestroyLabeledSet(&S);
  iftDestroyImage(&label);
  
  return(0);
}


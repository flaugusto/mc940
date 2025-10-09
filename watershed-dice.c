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

double Dice(  iftImage *bin_source,   iftImage *bin_target) {
    iftVerifyImageDomains(bin_source, bin_target, "iftDiceSimilarity");

    ulong vol_intersec = 0;
    ulong vol_sum      = 0;

    for (size_t i = 0; i < bin_target->n; i++) {
      vol_intersec += ((bin_source->val[i] != 0) && (bin_target->val[i] != 0));
      vol_sum      += ((bin_source->val[i] != 0) + (bin_target->val[i] != 0));
    }
    
    if((vol_intersec + vol_sum) == 0)
      return 1.0;

    double dice = (2.0 * vol_intersec) / (vol_sum);

    return dice;
}
  
int main(int argc, char *argv[])
{
  if (argc!=5){
    printf("Usage: %s <P1> <P2> <P3> <P4>\n",argv[0]);
    printf("P1: pasta com imagens \n");
    printf("P2: pasta com labels\n");
    printf("P3: pasta com arquivos de sementes\n");
    printf("P4: pasta de saída\n");
    exit(0);
  }

  iftFileSet  *fs       = iftLoadFileSetFromDirBySuffix(argv[1], ".png", true);  
  char seeds_name[2048],gt_path[2048], fileout[2048];
  double mean_dice = 0;

  for(int i=0;i<fs->n;i++){
    char *basename = iftFilename(fs->files[i]->path, ".png");
    sprintf(seeds_name,"%s%s%s", argv[3], basename, ".txt");
    sprintf(fileout, "%s%s%s", argv[4], basename, ".png");
    sprintf(gt_path, "%s%s%s", argv[2], basename,".png");
    iftMImage *img;
    iftImage *aux,*gt;

    aux = iftReadImageByExt(fs->files[i]->path);
    gt = iftReadImageByExt(gt_path);
    
    if (iftIsColorImage(aux)){
      img = iftImageToMImage(aux,LAB_CSPACE);
    } else {
      img = iftImageToMImage(aux,GRAY_CSPACE);
    }

    iftLabeledSet *S     = iftReadSeeds(aux, seeds_name);
    iftAdjRel *A         = iftCircular(1.0);  
    iftImage *label      = Watershed(img,A,S);
    mean_dice += Dice(label,gt);

    label = iftColorizeComp(label);
    iftWriteImageByExt(label,fileout);
    
    iftDestroyImage(&aux);  
    iftDestroyImage(&gt);
    iftDestroyMImage(&img);
    iftDestroyAdjRel(&A);
    iftDestroyLabeledSet(&S);
    iftDestroyImage(&label);
    free(basename);
  }
  printf("%f\n", mean_dice/fs->n);
  iftDestroyFileSet(&fs);

  return(0);
}


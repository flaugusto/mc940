#include "ift.h"

int estimate_arc_weight(iftMImage *img, iftMImage *trees, iftImage *label, int p, int q, int func_number)
{
}

iftImage *DynamicIFT(iftMImage *img, iftAdjRel *A, iftLabeledSet *S, int fn_num)
{
  iftGQueue *Q = NULL;
  int i, ch, p_root_index, p_index, q_index, tmp, arcw;
  iftVoxel voxel_p, voxel_q;
  iftLabeledSet *seeds = S;

  // Initialization
  iftImage *label = iftCreateImage(img->xsize, img->ysize, img->zsize);               // Mapa de rótulos (L)
  iftImage *cost = iftCreateImage(img->xsize, img->ysize, img->zsize);                // Mapa de custos (C)
  iftImage *root = iftCreateImage(img->xsize, img->ysize, img->zsize);                // Mapa de raízes (R)
  iftImage *pred = iftCreateImage(img->xsize, img->ysize, img->zsize);                // Mapa de predecessores (P)
  iftMImage *trees = iftCreateMImage(img->xsize, img->ysize, img->zsize, img->m + 1); // Mapa de árvores (Tr)
  Q = iftCreateGQueue(4097, img->n, cost->val);

  for (p_index = 0; p_index < img->n; p_index++)
  {
    cost->val[p_index] = IFT_INFINITY_INT;
    root->val[p_index] = p_index;
    pred->val[p_index] = NULL;
    /* initialize the trees map */
    for (ch = 0; ch < img->m; ch++)
      trees->val[p_index][ch] = 0;
  }

  while (seeds != NULL)
  {
    p_index = seeds->elem;
    label->val[p_index] = seeds->label;
    cost->val[p_index] = 0;
    iftInsertGQueue(&Q, p_index);
    seeds = seeds->next;
  }

  while (!iftEmptyGQueue(Q))
  {
    p_index = iftRemoveGQueue(Q);
    voxel_p = iftMGetVoxelCoord(img, p_index);
    p_root_index = root->val[p_index];

    /* copy/accumulate all feature channels from img into trees and
    use the last channel (index img->m - 1) as an accumulator (count) */
    int ch;
    for (ch = 0; ch < img->m; ++ch)
    {
      trees->val[p_root_index][ch] += img->val[p_root_index][ch];
    }
    /* increase the extra summary channel */
    trees->val[p_root_index][img->m - 1] += 1;

    for (i = 1; i < A->n; i++)
    {
      voxel_q = iftGetAdjacentVoxel(A, voxel_p, i);

      if (iftMValidVoxel(img, voxel_q))
      {
        q_index = iftMGetVoxelIndex(img, voxel_q);
        if (cost->val[q_index] > cost->val[p_index])
        {
          arcw = estimate_arc_weight(img, trees, label, p_index, q_index, fn_num);
          tmp = iftMax(cost->val[p_index], arcw);
          if (tmp < cost->val[q_index])
          {
            label->val[q_index] = label->val[p_index];
            cost->val[q_index] = tmp;
            pred->val[q_index] = p_index;
            root->val[q_index] = p_root_index;
            iftInsertGQueue(&Q, q_index);
          }
        }
      }
    }
  }

  iftDestroyGQueue(&Q);
  iftDestroyImage(&cost);

  return (label);
}

int main(int argc, char *argv[])
{
  if (argc != 4)
  {
    printf("Usage: %s <P1> <P2> <P3>\n", argv[0]);
    printf("P1: imagem original\n");
    printf("P2: arquivo de sementes\n");
    printf("P3: imagem de rótulos de saída\n");
    exit(0);
  }

  iftImage *aux = iftReadImageByExt(argv[1]);
  iftMImage *img;

  if (iftIsColorImage(aux))
  {
    img = iftImageToMImage(aux, LAB_CSPACE);
  }
  else
  {
    img = iftImageToMImage(aux, GRAY_CSPACE);
  }
  iftLabeledSet *S = iftReadSeeds(aux, argv[2]);
  iftAdjRel *A = iftCircular(1.0);
  iftImage *label = DynamicIFT(img, A, S, 1);

  iftWriteImageByExt(label, argv[3]);

  iftDestroyImage(&aux);
  iftDestroyMImage(&img);
  iftDestroyAdjRel(&A);
  iftDestroyLabeledSet(&S);
  iftDestroyImage(&label);

  return (0);
}

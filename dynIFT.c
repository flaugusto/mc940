#include "ift.h"

iftImage *iftDynamicSetPolicy(iftMImage *mimg, iftAdjRel *A, iftLabeledSet *seeds,
                              bool object, bool root, bool min, bool use_dist)
{
  iftImage *label = iftCreateImage(mimg->xsize, mimg->ysize, mimg->zsize);
  iftImage *pathval = iftCreateImage(mimg->xsize, mimg->ysize, mimg->zsize);
  iftImage *root_map = NULL; // Only for root-based policies

  iftDynamicSet_CIARP **S = NULL;
  iftGQueue *Q = iftCreateGQueue(255 * 2, mimg->n, pathval->val);

  // Initialize based on policy type
  if (object)
  {
    // Object policy: array indexed by label
    int n_labels = iftNumberOfLabels(seeds);
    S = iftAlloc(n_labels, sizeof(*S));
    for (int i = 0; i < n_labels; i++)
      S[i] = iftCreateDynamicSet_CIARP();
  }
  else
  {
    // Root-based policies: array indexed by pixel position
    S = iftAlloc(mimg->n, sizeof(*S));
    root_map = iftCreateImage(mimg->xsize, mimg->ysize, mimg->zsize);

    // Initialize root map
    for (int p = 0; p < mimg->n; p++)
      root_map->val[p] = IFT_NIL;
  }

  // Initialize pathval
  for (int p = 0; p < mimg->n; p++)
    pathval->val[p] = IFT_INFINITY_INT;

  // Initialize seeds
  for (iftLabeledSet *M = seeds; M != NULL; M = M->next)
  {
    int p = M->elem;
    label->val[p] = M->label;
    pathval->val[p] = 0;
    iftInsertGQueue(&Q, p);

    if (object)
    {
      // For object: insert into label-indexed array
      iftInsertDynamicSet_CIARP(S[label->val[p]], mimg, p);
    }
    else
    {
      // For root: insert into pixel-indexed array and set root
      root_map->val[p] = p;
      S[p] = iftCreateDynamicSet_CIARP();
      iftInsertDynamicSet_CIARP(S[p], mimg, p);
    }
  }

  // Main IFT loop
  while (!iftEmptyGQueue(Q))
  {
    int p = iftRemoveGQueue(Q);
    iftVoxel u = iftMGetVoxelCoord(mimg, p);

    // Insert into dynamic set (only for non-seeds in object policy)
    if (object && pathval->val[p] != 0)
    {
      iftInsertDynamicSet_CIARP(S[label->val[p]], mimg, p);
    }
    else if (!object && p != root_map->val[p])
    {
      iftInsertDynamicSet_CIARP(S[root_map->val[p]], mimg, p);
    }

    // Process neighbors
    for (int i = 1; i < A->n; i++)
    {
      iftVoxel v = iftGetAdjacentVoxel(A, u, i);

      if (iftMValidVoxel(mimg, v))
      {
        int q = iftMGetVoxelIndex(mimg, v);

        if (Q->L.elem[q].color != IFT_BLACK)
        {
          double arc_weight;
          int new_root = -1;

          if (object)
          {
            // Use current label's dynamic set
            arc_weight = iftDistDynamicSetMImage_CIARP(S[label->val[p]], mimg, q);
          }
          else if (min)
          {
            // Find minimum distance among all seeds with same label
            arc_weight = IFT_INFINITY_INT;
            for (iftLabeledSet *M = seeds; M != NULL; M = M->next)
            {
              if (M->label == label->val[p])
              {
                double maybe_arc = iftDistDynamicSetMImage_CIARP(S[M->elem], mimg, q);
                if (maybe_arc < arc_weight)
                {
                  arc_weight = maybe_arc;
                  new_root = M->elem;
                }
              }
            }
          }
          else
          {
            // For root: use current root's dynamic set
            arc_weight = iftDistDynamicSetMImage_CIARP(S[root_map->val[p]], mimg, q);
          }

          // Calculate path cost
          int tmp;
          if (use_dist)
          {
            if (object)
            {
              tmp = iftMax(pathval->val[p], arc_weight + iftMImageSqDist(mimg, p, q));
            }
            else
            {
              tmp = iftMax(pathval->val[p], arc_weight + iftMImageDist(mimg, p, q));
            }
          }
          else
          {
            tmp = iftMax(pathval->val[p], arc_weight);
          }

          // Update if better path found
          if (tmp < pathval->val[q])
          {
            if (Q->L.elem[q].color == IFT_GRAY)
              iftRemoveGQueueElem(Q, q);

            label->val[q] = label->val[p];
            pathval->val[q] = tmp;

            // Set root for root-based policies
            if (!object)
            {
              if (min)
              {
                root_map->val[q] = new_root;
              }
              else
              {
                root_map->val[q] = root_map->val[p];
              }
            }

            iftInsertGQueue(&Q, q);
          }
        }
      }
    }
  }

  // Cleanup
  iftDestroyImage(&pathval);
  if (root_map)
    iftDestroyImage(&root_map);

  if (object)
  {
    int n_labels = iftNumberOfLabels(seeds);
    for (int i = 0; i < n_labels; i++)
      iftDestroyDynamicSet_CIARP(&S[i]);
  }
  else
  {
    for (int p = 0; p < mimg->n; p++)
    {
      if (S[p] != NULL)
        iftDestroyDynamicSet_CIARP(&S[p]);
    }
  }

  iftFree(S);
  iftDestroyGQueue(&Q);

  return label;
}

iftImage *DynamicIFT(iftMImage *img, iftAdjRel *A, iftLabeledSet *S, int fn_num)
{
  iftImage *label = NULL;

  switch (fn_num)
  {
  case 1:
    label = iftDynamicSetPolicy(img, A, S, false, true, false, false); // w1
  case 2:
    label = iftDynamicSetPolicy(img, A, S, false, true, true, false); // w2
    break;
  case 3:
    label = iftDynamicSetPolicy(img, A, S, true, false, false, false); // w3
    break;
  case 4:
    label = iftDynamicSetPolicy(img, A, S, false, true, false, true); // w4
    break;
  case 5:
    label = iftDynamicSetPolicy(img, A, S, false, true, true, true); // w5
    break;
  case 6:
    label = iftDynamicSetPolicy(img, A, S, true, false, false, true); // w6
    break;
  default:
    break;
  }

  return (label);
}

double Dice(iftImage *bin_source, iftImage *bin_target)
{
  iftVerifyImageDomains(bin_source, bin_target, "iftDiceSimilarity");

  ulong vol_intersec = 0;
  ulong vol_sum = 0;

  for (size_t i = 0; i < bin_target->n; i++)
  {
    vol_intersec += ((bin_source->val[i] != 0) && (bin_target->val[i] != 0));
    vol_sum += ((bin_source->val[i] != 0) + (bin_target->val[i] != 0));
  }

  if ((vol_intersec + vol_sum) == 0)
    return 1.0;

  double dice = (2.0 * vol_intersec) / (vol_sum);

  return dice;
}

int main(int argc, char *argv[])
{
  if (argc != 5)
  {
    printf("Usage: %s <P1> <P2> <P3> <P4>\n", argv[0]);
    printf("P1: pasta com imagens \n");
    printf("P2: pasta com labels\n");
    printf("P3: pasta com arquivos de sementes\n");
    printf("P4: pasta de saída\n");
    exit(0);
  }

  iftFileSet *fs = iftLoadFileSetFromDirBySuffix(argv[1], ".png", true);
  char seeds_name[2048], gt_path[2048], fileout[2048], label_fileout[2048];
  double mean_dice = 0;
  int nb_functions = 6;

  for (int fn = 1; fn <= nb_functions; fn++)
  {
    mean_dice = 0;
    for (int i = 0; i < fs->n; i++)
    {
      char *basename = iftFilename(fs->files[i]->path, ".png");
      sprintf(seeds_name, "%s%s%s", argv[3], basename, ".txt");
      sprintf(fileout, "%s%s_w%d%s", argv[4], basename, fn, ".png");
      sprintf(gt_path, "%s%s%s", argv[2], basename, ".png");
      iftMImage *img;
      iftImage *aux, *gt;

      aux = iftReadImageByExt(fs->files[i]->path);
      gt = iftReadImageByExt(gt_path);

      if (iftIsColorImage(aux))
      {
        img = iftImageToMImage(aux, LAB_CSPACE);
      }
      else
      {
        img = iftImageToMImage(aux, GRAY_CSPACE);
      }

      iftLabeledSet *S = iftReadSeeds(aux, seeds_name);
      iftAdjRel *A = iftCircular(1.0);
      iftImage *label = DynamicIFT(img, A, S, fn);
      mean_dice += Dice(label, gt);

      iftImage *colorized = iftColorizeComp(label);
      sprintf(label_fileout, "%s%s_w%d_labels%s", argv[4], basename, fn, ".png");
      iftWriteImageByExt(colorized, fileout);
      iftWriteImageByExt(label, label_fileout);

      iftDestroyImage(&aux);
      iftDestroyImage(&gt);
      iftDestroyMImage(&img);
      iftDestroyAdjRel(&A);
      iftDestroyLabeledSet(&S);
      iftDestroyImage(&label);
      free(basename);
    }
    printf("w%d | mean dice: %f\n", fn, (mean_dice / fs->n));
  }
  iftDestroyFileSet(&fs);

  return (0);
}

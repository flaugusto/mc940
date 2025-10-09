#include "ift.h"

int main(int argc, char *argv[])
{
  if (argc != 4)
  {
    printf("Usage: %s <P1> <P2> <P3>\n", argv[0]);
    printf("P1: pasta com imagens originais\n");
    printf("P2: pasta com imagens de labels (bitmaps)\n");
    printf("P3: pasta de saída\n");
    exit(0);
  }

  iftFileSet *fs = iftLoadFileSetFromDirBySuffix(argv[1], ".png", true);
  char label_path[2048], fileout[2048];

  // Create a color table for labels
  int max_labels = 256; // Assuming labels are in range 0-255
  iftColorTable *ctb = iftCategoricalColorTable(max_labels);

  // Create adjacency relation for label drawing
  iftAdjRel *A = iftCircular(1.0);

  printf("Processing %ld original images (6 label files each = %ld total outputs)...\n", fs->n, fs->n * 6);

  for (int i = 0; i < fs->n; i++)
  {
    char *basename = iftFilename(fs->files[i]->path, ".png");
    printf("Processing original image: %s\n", basename);

    // Read original image once
    iftImage *orig = iftReadImageByExt(fs->files[i]->path);
    if (orig == NULL)
    {
      printf("Error: Could not read original image %s\n", fs->files[i]->path);
      free(basename);
      continue;
    }

    // Convert original to color if it's grayscale (do this once)
    iftImage *color_orig = NULL;
    if (iftIsColorImage(orig))
    {
      color_orig = iftCopyImage(orig);
    }
    else
    {
      // Create a grayscale color table for conversion
      iftColorTable *gray_ctb = iftGrayColorTable(256);
      color_orig = iftGrayImageToColorImage(orig, gray_ctb);
      iftDestroyColorTable(&gray_ctb);
    }

    // Process each of the 6 label files for this original image
    for (int w = 1; w <= 6; w++)
    {
      sprintf(label_path, "%s%s_w%d_labels.png", argv[2], basename, w);
      printf("  Processing label w%d: %s\n", w, label_path);

      // Read label image
      iftImage *label = iftReadImageByExt(label_path);
      if (label == NULL)
      {
        printf("  Warning: Could not read label image %s\n", label_path);
        continue;
      }

      // Check if images have the same dimensions
      if (orig->xsize != label->xsize || orig->ysize != label->ysize || orig->zsize != label->zsize)
      {
        printf("  Warning: Image dimensions don't match for %s w%d\n", basename, w);
        iftDestroyImage(&label);
        continue;
      }

      // Method 1: Simple overlay using iftColorizeCompOverImage
      iftImage *simple_result = iftColorizeCompOverImage(orig, label);
      sprintf(fileout, "%s%s_w%d_labeled_simple.png", argv[3], basename, w);
      iftWriteImageByExt(simple_result, fileout);
      printf("  Saved simple version: %s\n", fileout);

      // Method 2: Using iftDrawLabels with custom color table
      iftImage *detailed_result = iftCopyImage(color_orig);
      iftDrawLabels(detailed_result, label, ctb, A, true, 0.5f); // fill=true, alpha=0.5
      sprintf(fileout, "%s%s_w%d_labeled_detailed.png", argv[3], basename, w);
      iftWriteImageByExt(detailed_result, fileout);
      printf("  Saved detailed version: %s\n", fileout);

      // Cleanup for this label
      iftDestroyImage(&label);
      iftDestroyImage(&simple_result);
      iftDestroyImage(&detailed_result);
    }

    // Cleanup for this original image
    iftDestroyImage(&orig);
    iftDestroyImage(&color_orig);
    free(basename);
  }

  // Cleanup
  iftDestroyColorTable(&ctb);
  iftDestroyAdjRel(&A);
  iftDestroyFileSet(&fs);

  printf("Processing complete!\n");

  return 0;
}
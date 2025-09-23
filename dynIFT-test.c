#include "ift.h"

// Calcula a cor média de uma árvore dinâmica de forma eficiente.
iftColor GetDynamicTreeMeanColor(iftDynamicTree *tree) {
    iftColor mean_color;
    if (tree->size > 0) {
        mean_color.val = tree->sum_color.val / tree->size;
        mean_color.val[1] = tree->sum_color.val[1] / tree->size;
        mean_color.val[11] = tree->sum_color.val[11] / tree->size;
    } else {
        mean_color.val = mean_color.val[1] = mean_color.val[11] = 0;
    }
    return mean_color;
}

float iftDynamicArcWeight(int p, int q, iftImage *img, iftImage *root_map, iftDynamicTrees *dyn_trees, int function_id) {
    iftColor color_q = iftGetImageColor(img, q);
    float weight = 0.0;

    // Obtém a raiz da árvore à qual 'p' pertence.
    int root_p_idx = root_map->val[p]; 
    int tree_idx = dyn_trees->root_map[root_p_idx];
    iftDynamicTree *tree_p = dyn_trees->trees[tree_idx];

    switch (function_id) {
        case 1: // Implementação de w1(p, q) = ||µ_R(p) - I(q)|| 

                iftColor mean_color_tree_p = GetDynamicTreeMeanColor(tree_p);
                // Assume iftColorDistance como a distância Euclidiana no espaço de cor CIELab.
                weight = iftColorDistance(mean_color_tree_p, color_q); 
            }
            break;

        case 3: // Implementação de w3(p, q) = ||µ_L(p) - I(q)||
            {
                // Para w3, seria necessário calcular a média de todas as árvores do mesmo rótulo.
                // Isso exigiria uma estrutura de dados adicional para agrupar árvores por rótulo e
                // calcular a cor média do objeto inteiro dinamicamente.
                // (O esboço é simplificado para maior clareza).
                // Por simplicidade, usaremos a média da árvore de 'p' como aproximação.
                iftColor mean_color_obj_p = GetDynamicTreeMeanColor(tree_p); // Aproximação
                weight = iftColorDistance(mean_color_obj_p, color_q);
            }
            break;
        
        // Outros casos para w2, w4, w5, w6, etc.
        default: // Peso padrão, como no IFT convencional.
            {
                iftColor color_p = iftGetImageColor(img, p);
                weight = iftColorDistance(color_p, color_q);
            }
            break;
    }
    return weight;
}

/**
 * @brief Implementa o algoritmo Dynamic IFT para a função de conectividade fmax.
 * @param img Imagem de entrada (com cores, ex: CIELab).
 * @param A Relação de adjacência (ex: 4-vizinhança).
 * @param S Conjunto de sementes.
 * @param weight_function_id ID que especifica qual função de peso dinâmico usar.
 * @return Uma imagem de rótulos com a segmentação resultante.
 */
 iftImage *iftDynamicIFT(iftMImage *img, iftAdjRel *A, iftLabeledSet *S, int weight_function_id) {
    // ---- 1. Inicialização (Linhas 1-5 do Algoritmo 1) ----

    iftImage  *label = iftCreateImage(img->xsize, img->ysize, img->zsize); // Mapa de rótulos (L)
    iftImage  *cost  = iftCreateImage(img->xsize, img->ysize, img->zsize); // Mapa de custos (C)
    iftImage  *root  = iftCreateImage(img->xsize, img->ysize, img->zsize); // Mapa de raízes (R)
    iftImage  *pred  = iftCreateImage(img->xsize, img->ysize, img->zsize); // Mapa de predecessores (P)
    iftGQueue *Q     = iftCreateGQueue(IFT_QSIZE, img->n, cost->val); // Fila de prioridades (Q)

    // Inicialização das árvores dinâmicas
    iftDynamicTrees *dyn_trees = CreateDynamicTrees(S); // Função auxiliar para alocar a estrutura
    
    // Inicializa todos os pixels
    for (int p = 0; p < img->n; p++) {
        cost->val[p] = IFT_INFINITY_FLT;
        pred->val[p] = IFT_NIL;
        root->val[p] = p; // Inicialmente, cada pixel é sua própria raiz
        iftInsertGQueue(&Q, p);
    }

    // Processa as sementes
    iftLabeledSet *s = S;
    while (s != NULL) {
        int p = s->elem;
        cost->val[p]  = 0;
        label->val[p] = s->label;
        root->val[p]  = p; // A semente é a raiz de seu próprio caminho
        iftUpdateGQueue(Q, p);
        s = s->next;
    }
    
    // ---- 2. Loop Principal (Linhas 6-13 do Algoritmo 1) ----

    while (!iftEmptyGQueue(Q)) {
        // 7. Remove o pixel 'p' com menor custo da fila.   
        int p = iftRemoveGQueue(Q);
        
        // **PASSO ADICIONAL DO DYNIFT**: Adiciona 'p' à sua árvore dinâmica correspondente.
        // Isso "congela" o caminho ótimo para 'p' e atualiza as estatísticas da árvore.
        int root_p_idx = root->val[p];
        int tree_idx = dyn_trees->root_map[root_p_idx];
        iftDynamicTree *tree_p = dyn_trees->trees[tree_idx];
        
        // Adiciona o pixel e atualiza a soma das cores e o tamanho
        iftInsertSet(&tree_p->pixels, p);
        iftColor color_p = iftGetImageColor(img, p);
        tree_p->sum_color.val += color_p.val;
        tree_p->sum_color.val[1] += color_p.val[1];
        tree_p->sum_color.val[11] += color_p.val[11];
        tree_p->size++;

        // 8. Para cada vizinho 'q' de 'p'.
        for (int i = 0; i < A->n; i++) {
            iftVoxel u = iftGetVoxelCoord(img, p);
            iftVoxel v = iftGetAdjacentVoxel(A, u, i);

            if (iftValidVoxel(img, v)) {
                int q = iftGetVoxelIndex(img, v);

                // Processa apenas pixels que ainda estão na fila.
                if (Q->color[q] != IFT_BLACK) {
                    // 9. **PASSO CRÍTICO DO DYNIFT**: Estima o peso w(p, q) dinamicamente.
                    float arc_weight = iftDynamicArcWeight(p, q, img, root, dyn_trees, weight_function_id);

                    // 10. Calcula o custo do novo caminho.
                    float tmp = IFT_MAX(cost->val[p], arc_weight);

                    // 11-13. Se um caminho melhor for encontrado para 'q'.
                    if (tmp < cost->val[q]) {
                        cost->val[q]  = tmp;
                        label->val[q] = label->val[p];
                        root->val[q]  = root->val[p];
                        pred->val[q]  = p;
                        iftUpdateGQueue(Q, q);
                    }
                }
            }
        }
    }

    // Libera memória
    iftDestroyGQueue(&Q);
    iftDestroyImage(&cost);
    iftDestroyImage(&root);
    iftDestroyImage(&pred);
    DestroyDynamicTrees(&dyn_trees); // Função auxiliar para liberar a estrutura das árvores

    return label; // Retorna o mapa de rótulos (segmentação)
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
  iftImage *label      = iftDynamicIFT(img,A,S,1);

  iftWriteImageByExt(label,argv[3]);
  
  iftDestroyImage(&aux);  
  iftDestroyMImage(&img);
  iftDestroyAdjRel(&A);
  iftDestroyLabeledSet(&S);
  iftDestroyImage(&label);
  
  return(0);
}
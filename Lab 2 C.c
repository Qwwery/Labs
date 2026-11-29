#include <stdlib.h>
#include <stdio.h>
#ifdef _WIN32
#include <windows.h>
#endif

void move_cw(int **A, int n, int m) {
    int top = 0, bottom = n - 1, left = 0, right = m - 1;
    int saved = A[0][0];
    int started = 0;
    
    while (top <= bottom && left <= right) {
        for (int j = left; j <= right; j++) {
            if (!started) { started = 1; continue; }
            int tmp = A[top][j];
            A[top][j] = saved;
            saved = tmp;
        }
        top++;
        
        for (int i = top; i <= bottom; i++) {
            int tmp = A[i][right];
            A[i][right] = saved;
            saved = tmp;
        }
        right--;
        
        if (top <= bottom) {
            for (int j = right; j >= left; j--) {
                int tmp = A[bottom][j];
                A[bottom][j] = saved;
                saved = tmp;
            }
            bottom--;
        }
        
        if (left <= right) {
            for (int i = bottom; i >= top; i--) {
                int tmp = A[i][left];
                A[i][left] = saved;
                saved = tmp;
            }
            left++;
        }
    }
    A[0][0] = saved;
}

void move_ccw(int **A, int n, int m) {
    int top = 0, bottom = n - 1, left = 0, right = m - 1;
    int saved = A[0][m - 1];
    int started = 0;
    
    while (top <= bottom && left <= right) {
        for (int j = right; j >= left; j--) {
            if (!started) { started = 1; continue; }
            int tmp = A[top][j];
            A[top][j] = saved;
            saved = tmp;
        }
        top++;
        
        if (left <= right) {
            for (int i = top; i <= bottom; i++) {
                int tmp = A[i][left];
                A[i][left] = saved;
                saved = tmp;
            }
            left++;
        }
        
        if (top <= bottom) {
            for (int j = left; j <= right; j++) {
                int tmp = A[bottom][j];
                A[bottom][j] = saved;
                saved = tmp;
            }
            bottom--;
        }
        
        if (left <= right) {
            for (int i = bottom; i >= top; i--) {
                int tmp = A[i][right];
                A[i][right] = saved;
                saved = tmp;
            }
            right--;
        }
    }
    A[0][m - 1] = saved;
}

int **alloc_matrix(int n, int m) {
    int **A = (int **)malloc(n * sizeof(int *));
    if (!A) return NULL;
    for (int i = 0; i < n; i++) {
        A[i] = (int *)malloc(m * sizeof(int));
        if (!A[i]) {
            for (int k = 0; k < i; k++) free(A[k]);
            free(A);
            return NULL;
        }
    }
    return A;
}

void free_matrix(int **A, int n) {
    for (int i = 0; i < n; i++) free(A[i]);
    free(A);
}

int main() {
    int n, m, lab;
    printf("Input lab number (27 or 28): ");
    if (scanf("%d", &lab) != 1 || (lab != 27 && lab != 28)) {
        printf("Error: enter 27 or 28\n");
        return 0;
    }
    
    printf("Input size (n m): ");
    if (scanf("%d %d", &n, &m) != 2 || n < 1 || n > 20 || m < 1 || m > 20) {
        printf("Error input\n");
        return 0;
    }
    
    int **A = alloc_matrix(n, m);
    if (!A) {
        printf("Memory allocation error\n");
        return 0;
    }
    
    printf("Input matrix:\n");
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            if (scanf("%d", &A[i][j]) == 0) {
                printf("Error input\n");
                free_matrix(A, n);
                return 0;
            }
    
    printf("Initial matrix:\n");
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++)
            printf("%3d ", A[i][j]);
        printf("\n");
    }
    
    printf("Press Enter to shift, Space to continue, any other key to exit...\n");
    
    while (1) {
        if (lab == 27)
            move_cw(A, n, m);
        else
            move_ccw(A, n, m);
        
        printf("\nAfter shift:\n");
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++)
                printf("%3d ", A[i][j]);
            printf("\n");
        }
        
        char ch;
        scanf("%c", &ch);
        if (ch != '\n' && ch != ' ') break;
    }
    
    free_matrix(A, n);
    return 0;
}
#ifndef LSPICE_DENSE_MATRIX_H
#define LSPICE_DENSE_MATRIX_H

#include <vector>

// 仅供 MNA 调试打印和小矩阵检查使用；实际求解一律走 SparseLU/KLU。
using DenseMatrix = std::vector<std::vector<double>>;

#endif

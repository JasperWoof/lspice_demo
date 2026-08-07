#ifndef LSPICE_PARSE_H
#define LSPICE_PARSE_H

#include <iosfwd>
#include <list>
#include <string>
#include <vector>

// Element 是 parser 的输出记录。
// 这一层只保存网表文本里的信息，不负责节点编号，也不负责 MNA stamp。
struct Element {
    std::string name;                  // 元件名，例如 R1、V1、M1、.MODEL
    char type = '\0';                  // 元件类型，取 name 的第一个字符，例如 R/V/I/M/.
    std::vector<std::string> nodes;    // 节点名列表。先保存字符串，后续再映射成矩阵编号。
    std::string controlName;           // F/H 使用的控制电压源名，例如 VSENSE。
    std::string modelName;             // D/Q/M 使用的模型名。
    std::string valueText;             // 原始数值文本，例如 10k、1u、5。
    double value = 0.0;                // valueText 转成 double 后的值。
    std::vector<std::string> params;   // 额外参数，例如 W=10u、L=1u、IS=1e-14。
    int lineNumber = 0;                // 原始网表行号，方便后续报错。
    std::string rawLine;               // 去注释、续行合并后的逻辑行。
};

std::string toUpperCopy(std::string s);
double parseValue(const std::string& s);
void parseNetlist(std::istream& input, std::list<Element>& circuit);
// 将文本层得到的网表做预处理：求值 .PARAM、收集并递归展开 .SUBCKT/X。
// 输出不再包含 .PARAM/.SUBCKT/.ENDS/X，随后可直接交给语义层的两遍扫描。
void preprocessNetlist(std::list<Element>& circuit);
void printElement(const Element& e);

#endif

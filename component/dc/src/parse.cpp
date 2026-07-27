#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "parse.h"

using namespace std;

// 去掉字符串首尾空白。
// 虽然 >> 会跳过 token 前空白，但判断注释、.END、+ 续行时需要先 trim。
string trim(const string& s) {
    size_t first = 0;
    while (first < s.size() && isspace(static_cast<unsigned char>(s[first]))) {
        first++;
    }

    size_t last = s.size();
    while (last > first && isspace(static_cast<unsigned char>(s[last - 1]))) {
        last--;
    }

    return s.substr(first, last - first);
}

// 返回一个大写副本，不修改调用者传入的原字符串。
// 元件名和控制源名通常大小写不敏感，所以统一成大写方便后续查表。
string toUpperCopy(string s) {
    for (char& c : s) {
        c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
    }
    return s;
}

// 判断逻辑行是否是网表结束标记。
bool startsWithEnd(const string& line) {
    string upper = toUpperCopy(trim(line));
    return upper == ".END" || upper == "END";
}

// 处理注释：
//   * / ; / % / $ 位于行首时表示整行注释
//   ; / % / $ 位于行中时表示行尾注释
// 注意：SPICE 常用 * 做整行注释，;/$ 做行尾注释。这里额外兼容 %。
string removeComment(const string& line) {
    string stripped = trim(line);
    if (stripped.empty()) {
        return "";
    }

    //处理某一行开头有注释符号的情况，删除整行

    if (stripped[0] == '*' || stripped[0] == ';' ||
        stripped[0] == '%' || stripped[0] == '$') {
        return "";
    }

    //处理某一行中间有注释符号的情况，删除注释符号及其后面的内容
    size_t commentPos = line.find_first_of(";$%");
    if (commentPos != string::npos) {
        return line.substr(0, commentPos);
    }

    return line;
}

// 把一行拆成按空白分隔的 token。
// 例如 "R1 in out 1k" -> ["R1", "in", "out", "1k"]。
vector<string> splitTokens(const string& line) {
    vector<string> tokens;
    string token;
    stringstream ss(line);

    while (ss >> token) {
        tokens.push_back(token);
    }

    return tokens;
}

	// 判断一个字符串是否能以数字开头解析。
	
	bool hasNumberPrefix(const string& s) {
	    if (s.empty()) {
	        return false;
	    }

    // 利用 strtod 的行为：它尝试从字符串开头解析数字，并把第二个参数（char**）
	// 指向解析停止的位置（数字后一位）。如果 end 相比 s.c_str() 发生了移动，说明 strtod 成功
	// 吃掉了至少一个数字字符，即字符串确实以数字开头。
	// 例如 "10k" → end 指向 'k'，end != s.c_str() → true。
	// 例如 "k"   → end 停在 'k' 原地不动，end == s.c_str() → false。
	    char* end = nullptr;
	    strtod(s.c_str(), &end);
	    return end != s.c_str();
	}

// 解析 SPICE 常见数值后缀。
// 例如 10k -> 10000，1u -> 1e-6，2meg -> 2e6。
double parseValue(const string& s) {
    if (s.empty()) {
        return 0.0;
    }

    char* end = nullptr;
    double val = strtod(s.c_str(), &end);
    string suffix = toUpperCopy(string(end));

    if (suffix.find("MEG") != string::npos) return val * 1e6;
    if (suffix.find("T") != string::npos) return val * 1e12;
    if (suffix.find("G") != string::npos) return val * 1e9;
    if (suffix.find("K") != string::npos) return val * 1e3;
    if (suffix.find("M") != string::npos) return val * 1e-3;
    if (suffix.find("U") != string::npos) return val * 1e-6;
    if (suffix.find("N") != string::npos) return val * 1e-9;
    if (suffix.find("P") != string::npos) return val * 1e-12;
    if (suffix.find("F") != string::npos) return val * 1e-15;
    return val;
}

//下面这几个函数用于解析网表中的元件信息，分成nodes，params，并将其存储在 Element 结构体中。
// 从 tokens[first] 开始，取 count 个 token 作为节点名。
// e 是可修改引用，因为要把节点 push 到 e.nodes 里。
void appendNodes(Element& e, const vector<string>& tokens, size_t first, size_t count) {
    for (size_t i = 0; i < count && first + i < tokens.size(); i++) {
        e.nodes.push_back(tokens[first + i]);
    }
}

// 从 tokens[first] 开始，把剩余 token 全部作为额外参数保存。
// 如果 first >= tokens.size()，循环不会执行，所以调用处不需要额外 if。
void appendParams(Element& e, const vector<string>& tokens, size_t first) {
    for (size_t i = first; i < tokens.size(); i++) {
        e.params.push_back(tokens[i]);
    }
}

// 保存原始 value token，并在它像数值时解析成 double。
// valueText 用来保留用户写法，value 用来给后续 stamp 使用，给某个element存值。
void setValue(Element& e, const string& token) {
    e.valueText = token;
    if (hasNumberPrefix(token)) {
        e.value = parseValue(token);
    }
}

// 解析一条已经去注释、已合并续行的逻辑行。
// 这里根据元件名字的第一个字符决定 token 的含义。
Element parseElementLine(const string& line, int lineNumber) {
    vector<string> tokens = splitTokens(line);
    Element e;
    e.lineNumber = lineNumber;
    e.rawLine = line;

    if (tokens.empty()) {
        return e;
    }

    //获取最前面的token为name，name的第一个字符为type

    e.name = toUpperCopy(tokens[0]);
    e.type = e.name[0];

    // 点命令先只保留参数，例如 .MODEL dmod D IS=1e-14。
    // 模型表会在 parser 之后的阶段单独建立。
    if (e.type == '.') {
        //这里把后面的所有token都作为params保存起来
        appendParams(e, tokens, 1);
        return e;
    }

    // 二端元件：name n+ n- value [params...]
    if (e.type == 'R' || e.type == 'C' || e.type == 'L' ||
        e.type == 'V' || e.type == 'I') {
        appendNodes(e, tokens, 1, 2);
        if (tokens.size() > 3) {
            setValue(e, tokens[3]);
        }
        appendParams(e, tokens, 4);
        return e;
    }

    // 二极管：Dname anode cathode model [params...]
    if (e.type == 'D') {
        appendNodes(e, tokens, 1, 2);
        if (tokens.size() > 3) {
            e.modelName = tokens[3];
        }
        appendParams(e, tokens, 4);
        return e;
    }

    // BJT：Qname collector base emitter model [params...]
    if (e.type == 'Q') {
        appendNodes(e, tokens, 1, 3);
        if (tokens.size() > 4) {
            e.modelName = tokens[4];
        }
        appendParams(e, tokens, 5);
        return e;
    }

    // MOS：Mname drain gate source bulk model [params...]
    if (e.type == 'M') {
        appendNodes(e, tokens, 1, 4);
        if (tokens.size() > 5) {
            e.modelName = tokens[5];
        }
        appendParams(e, tokens, 6);
        return e;
    }

    // E/VCVS 与 G/VCCS：name out+ out- ctrl+ ctrl- gain
    if (e.type == 'E' || e.type == 'G') {
        appendNodes(e, tokens, 1, 4);
        if (tokens.size() > 5) {
            setValue(e, tokens[5]);
        }
        appendParams(e, tokens, 6);
        return e;
    }

    // F/CCCS 与 H/CCVS：name out+ out- controlVoltageSourceName gainOrR
    // controlName 指向一个电压源名，后续 stamp 时用它查支路电流未知量。
    if (e.type == 'F' || e.type == 'H') {
        appendNodes(e, tokens, 1, 2);
        if (tokens.size() > 3) {
            e.controlName = toUpperCopy(tokens[3]);
        }
        if (tokens.size() > 4) {
            setValue(e, tokens[4]);
        }
        appendParams(e, tokens, 5);
        return e;
    }

    // 未知类型不直接报错，先把剩余 token 留在 params。
    // 这样 parser 宽容一些，后续阶段可以给出更准确的诊断。
    appendParams(e, tokens, 1);
    return e;
}

// 解析一条逻辑行并追加到 circuit。
// 返回 false 表示遇到 .END/END，调用者应该停止读取。
bool parseLogicalLine(const string& line, int lineNumber, list<Element>& circuit) {
    string noComment = trim(removeComment(line));
    if (noComment.empty()) {
        return true;
    }
    // 遇到 .END/END，说明网表结束，调用者应该停止读取。
    if (startsWithEnd(noComment)) {
        return false;
    }

    //对元件行进行解析，得到Element结构体，并将其加入circuit链表中
    Element e = parseElementLine(noComment, lineNumber);
    if (!e.name.empty()) {
        circuit.push_back(e);
    }

    return true;
}

// 从任意输入流读取网表：可以是 cin，也可以是 ifstream 文件流。
// 输出结果追加到 circuit 链表里。
void parseNetlist(istream& input, list<Element>& circuit) {
    string rawLine;
    string pendingLine;
    int pendingLineNumber = 0;
    int lineNumber = 0;

    while (getline(input, rawLine)) {
        //物理行数
        lineNumber++;

        string noComment = trim(removeComment(rawLine));
        if (noComment.empty()) {
            continue;
        }

        //处理边界情况：如果有pendingLine，且当前行是.END/END，则先解析pendingLine，再返回。
        if (startsWithEnd(noComment)) {
            if (!pendingLine.empty()) {
                parseLogicalLine(pendingLine, pendingLineNumber, circuit);
            }
            return;
        }

        // SPICE 续行：以 + 开头的行拼到上一条逻辑行后面。
        if (!noComment.empty() && noComment[0] == '+') {
            if (!pendingLine.empty()) {
                // 拼接续行时在中间加一个空格，避免 token 连在一起。
                pendingLine += " ";
                pendingLine += trim(noComment.substr(1));
            }
            continue;
        }

        // 读到新的普通行，说明上一条 pendingLine 已经完整，可以解析。
        // 为了确保没有续行，所以是读到了下一行，确认没有后，再处理上一行（存储下来的pendingline）
        if (!pendingLine.empty()) {
            //读到END了说明parse结束
            if (!parseLogicalLine(pendingLine, pendingLineNumber, circuit)) {
                return;
            }
        }

        pendingLine = noComment;
        //逻辑行起始的物理行号
        pendingLineNumber = lineNumber;
    }

    // 文件结束后，最后一条 pendingLine 还没有被新普通行触发解析。
    if (!pendingLine.empty()) {
        parseLogicalLine(pendingLine, pendingLineNumber, circuit);
    }
}

// 打印 parser 的结果，方便人工检查。
// 后续真正作为库使用时，这个函数可以搬到测试或调试文件里。
void printElement(const Element& e) {
    cout << "[" << e.name << "]"
         << "\t类型:" << e.type
         << "\t行号:" << e.lineNumber
         << "\t节点:";

    if (e.nodes.empty()) {
        cout << "-";
    } else {
        for (size_t i = 0; i < e.nodes.size(); i++) {
            if (i > 0) cout << ",";
            cout << e.nodes[i];
        }
    }

    if (!e.controlName.empty()) {
        cout << "\t控制:" << e.controlName;
    }

    if (!e.modelName.empty()) {
        cout << "\t模型:" << e.modelName;
    }

    if (!e.valueText.empty()) {
        cout << "\t值:" << e.valueText << "(" << e.value << ")";
    }

    if (!e.params.empty()) {
        cout << "\t参数:";
        for (size_t i = 0; i < e.params.size(); i++) {
            if (i > 0) cout << ",";
            cout << e.params[i];
        }
    }

    cout << endl;
}

// 测试入口：
// 这个 main 只是为了单独验证 parser 是否能从 cin 或网表文件读入并打印结果。
// 后续做完整 DC 分析时，parse.cpp 会更适合作为模块使用，主程序会放到别的文件。
#ifdef PARSE_TEST_MAIN
int main(int argc, char* argv[]) {
    list<Element> circuit;

    if (argc > 1) {
        ifstream file(argv[1]);
        if (!file) {
            cerr << "无法打开网表文件: " << argv[1] << endl;
            return 1;
        }

        parseNetlist(file, circuit);
    } else {
        cout << "--- 欢迎使用电路网表解析器 ---" << endl;
        cout << "请粘贴网表内容（以 .END 或 END 结尾）：" << endl;
        parseNetlist(cin, circuit);
    }

    cout << "\n--- 解析完成，共有 " << circuit.size() << " 条记录 ---" << endl;
    for (const Element& e : circuit) {
        printElement(e);
    }

    return 0;
}
#endif

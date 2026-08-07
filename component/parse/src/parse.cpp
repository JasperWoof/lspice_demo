#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>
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
    stringstream ss(line); //把line的内容放入流里，后续直接每次读一个空白分割的token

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
    //从end开始的全部转换成C++的string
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
            // SPICE 的独立源允许 "V1 p n DC 5"；DC 不是数值本身。
            if ((e.type == 'V' || e.type == 'I') &&
                toUpperCopy(tokens[3]) == "DC" && tokens.size() > 4) {
                setValue(e, tokens[4]);
                appendParams(e, tokens, 5);
                return e;
            }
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
        // lab 中有 Q c b e 0 model 这种第四端接地的写法。当前 BJT
        // 方程仍是三端 Ebers--Moll，因此地端不另加未知量，但必须跳过它，
        // 不能把 0 当作 model name。普通 Q c b e model [params] 不受影响。
        size_t modelIndex = 4;
        if (tokens.size() > 5 &&
            (toUpperCopy(tokens[4]) == "0" || toUpperCopy(tokens[4]) == "GND")) {
            modelIndex = 5;
        }
        if (tokens.size() > modelIndex) {
            e.modelName = tokens[modelIndex];
        }
        appendParams(e, tokens, modelIndex + 1);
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

    // 子电路实例：节点数由被调用的 .SUBCKT 决定，所以这里先把模型名
    // （最后一个非参数 token）与节点列表分开；真正的端口数检查放到展开层。
    if (e.type == 'X') {
        size_t modelPosition = tokens.size();
        for (size_t i = 1; i < tokens.size(); ++i) {
            string upper = toUpperCopy(tokens[i]);
            if (upper == "PARAMS:" || tokens[i].find('=') != string::npos) {
                modelPosition = i;
                break;
            }
        }
        if (modelPosition > 1) {
            size_t modelIndex = modelPosition - 1;
            appendNodes(e, tokens, 1, modelIndex - 1);
            e.modelName = tokens[modelIndex];
            appendParams(e, tokens, modelPosition);
        }
        return e;
    }

    // 未知类型不直接报错，先把剩余 token 留在 params。
    // 这样 parser 宽容一些，后续阶段可以给出更准确的诊断。
    appendParams(e, tokens, 1);
    return e;
}

// 解析一条已经去注释、拼接续行并 trim 的逻辑行，追加到 circuit。
void parseLogicalLine(const string& line, int lineNumber, list<Element>& circuit) {
    //对元件行进行解析，得到Element结构体，并将其加入circuit链表中
    Element e = parseElementLine(line, lineNumber);
    if (!e.name.empty()) {
        circuit.push_back(e);
    }
}

// 从任意输入流读取网表：可以是 cin，也可以是 ifstream 文件流。
// 输出结果追加到 circuit 链表里。
void parseRawNetlist(istream& input, list<Element>& circuit) {
    string rawLine;
    string pendingLine;
    int pendingLineNumber = 0;
    int lineNumber = 0;
    bool firstLogicalRecord = true;
    auto looksLikeTitle = [](const string& text) {
        vector<string> tokens = splitTokens(text);
        if (tokens.empty()) return false;
        if (tokens.size() == 1) return true;
        char kind = static_cast<char>(toupper(static_cast<unsigned char>(tokens[0][0])));
        string primitives = "RCLVIDQMEFGHX.";
        if (primitives.find(kind) == string::npos) return true;
        auto isSourceOrNumber = [](const string& token) {
            string upper = toUpperCopy(token);
            return upper == "DC" || upper.rfind("PULSE", 0) == 0 ||
                   upper.rfind("SIN", 0) == 0 || upper.rfind("PWL", 0) == 0 ||
                   hasNumberPrefix(token) || token.front() == '{';
        };
        if ((kind == 'R' || kind == 'C' || kind == 'L' || kind == 'V' || kind == 'I') &&
            (tokens.size() < 4 || !isSourceOrNumber(tokens[3]))) return true;
        if ((kind == 'E' || kind == 'G') &&
            (tokens.size() < 6 || !hasNumberPrefix(tokens[5]))) return true;
        if ((kind == 'F' || kind == 'H') &&
            (tokens.size() < 5 || !hasNumberPrefix(tokens[4]))) return true;
        // 这是 lab/D1.sp 的 "DIFFICULT CIRCUIT ..." 一类标题：看似 D
        // 卡，但 model 位置是一个数，不可能是可用的二极管模型名。
        if (kind == 'D' && (tokens.size() < 4 || hasNumberPrefix(tokens[3]))) return true;
        if (kind == 'Q' && (tokens.size() < 5 ||
                            (tokens.size() > 4 && hasNumberPrefix(tokens[4])))) return true;
        if (kind == 'M' && (tokens.size() < 6 || hasNumberPrefix(tokens[5]) ||
                            text.find('(') != string::npos)) return true;
        return false;
    };
    auto flushPending = [&]() {
        if (pendingLine.empty()) return;
        // 标准 SPICE 首行是标题；lab 中 DIFPAIR/MOSMEM 恰好以 D/M 开头，
        // 不跳过会被误认成器件。只在首行符合标题启发式时跳过，保留项目
        // 原有以 V/R 等元件直接开头的无标题网表。
        if (!(firstLogicalRecord && looksLikeTitle(pendingLine))) {
            parseLogicalLine(pendingLine, pendingLineNumber, circuit);
        }
        firstLogicalRecord = false;
        pendingLine.clear();
    };
    // 逐行读取，存入rawline
    while (getline(input, rawLine)) {
        //物理行数
        lineNumber++;

        string noComment = trim(removeComment(rawLine)); //先做去空格处理
        if (noComment.empty()) {
            continue;
        }

        //处理边界情况：如果有pendingLine，且当前行是.END/END，则先解析pendingLine，再返回。
        if (startsWithEnd(noComment)) {
            flushPending();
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
            flushPending();
        }

        pendingLine = noComment;
        //逻辑行起始的物理行号
        pendingLineNumber = lineNumber;
    }

    // 文件结束后，最后一条 pendingLine 还没有被新普通行触发解析。
    flushPending();
}

namespace {

using ParameterMap = map<string, double>;

bool isGroundNode(const string& name) {
    string upper = toUpperCopy(name);
    return upper == "0" || upper == "GND";
}

string numericText(double value) {
    ostringstream out;
    out << setprecision(17) << value;
    return out.str();
}

string stripExpressionDelimiters(string text) {
    text = trim(text);
    if (text.size() >= 2 &&
        ((text.front() == '\'' && text.back() == '\'') ||
         (text.front() == '{' && text.back() == '}'))) {
        return text.substr(1, text.size() - 2);
    }
    return text;
}

// 小型 .PARAM 表达式求值器。数值 token 继续使用 parseValue，因此 k/u/n/
// meg 等 SPICE 后缀在表达式内外保持一致。
class ExpressionParser {
public:
    ExpressionParser(const string& text, const ParameterMap& parameters)
        : text_(stripExpressionDelimiters(text)), parameters_(parameters) {}

    double parse() {
        double value = parseAddSubtract();
        skipSpace();
        if (position_ != text_.size()) {
            throw runtime_error(".PARAM 表达式无法解析: " + text_);
        }
        return value;
    }

private:
    void skipSpace() {
        while (position_ < text_.size() &&
               isspace(static_cast<unsigned char>(text_[position_]))) ++position_;
    }

    bool consume(char expected) {
        skipSpace();
        if (position_ < text_.size() && text_[position_] == expected) {
            ++position_;
            return true;
        }
        return false;
    }

    double parseAddSubtract() {
        double value = parseMultiplyDivide();
        while (true) {
            if (consume('+')) value += parseMultiplyDivide();
            else if (consume('-')) value -= parseMultiplyDivide();
            else return value;
        }
    }

    double parseMultiplyDivide() {
        double value = parseUnary();
        while (true) {
            if (consume('*')) value *= parseUnary();
            else if (consume('/')) value /= parseUnary();
            else return value;
        }
    }

    double parseUnary() {
        if (consume('+')) return parseUnary();
        if (consume('-')) return -parseUnary();
        return parsePrimary();
    }

    string parseIdentifier() {
        skipSpace();
        size_t begin = position_;
        while (position_ < text_.size()) {
            unsigned char c = static_cast<unsigned char>(text_[position_]);
            if (!isalnum(c) && c != '_' && c != '$') break;
            ++position_;
        }
        return text_.substr(begin, position_ - begin);
    }

    double parseFunction(const string& name) {
        vector<double> args;
        if (!consume(')')) {
            do {
                args.push_back(parseAddSubtract());
            } while (consume(','));
            if (!consume(')')) {
                throw runtime_error(".PARAM 函数缺少右括号: " + name);
            }
        }
        string upper = toUpperCopy(name);
        if (upper == "SQRT" && args.size() == 1) return sqrt(args[0]);
        if ((upper == "ABS") && args.size() == 1) return fabs(args[0]);
        if ((upper == "EXP") && args.size() == 1) return exp(args[0]);
        if ((upper == "LOG" || upper == "LN") && args.size() == 1) return log(args[0]);
        if ((upper == "SIN") && args.size() == 1) return sin(args[0]);
        if ((upper == "COS") && args.size() == 1) return cos(args[0]);
        if ((upper == "TAN") && args.size() == 1) return tan(args[0]);
        if ((upper == "POW") && args.size() == 2) return pow(args[0], args[1]);
        if ((upper == "MIN") && args.size() == 2) return min(args[0], args[1]);
        if ((upper == "MAX") && args.size() == 2) return max(args[0], args[1]);
        throw runtime_error("不支持的 .PARAM 函数或参数个数: " + name);
    }

    double parsePrimary() {
        skipSpace();
        if (consume('(')) {
            double value = parseAddSubtract();
            if (!consume(')')) throw runtime_error(".PARAM 表达式缺少右括号: " + text_);
            return value;
        }
        if (position_ >= text_.size()) {
            throw runtime_error(".PARAM 表达式缺少操作数: " + text_);
        }
        unsigned char first = static_cast<unsigned char>(text_[position_]);
        if (isalpha(first) || first == '_') {
            string identifier = parseIdentifier();
            if (consume('(')) return parseFunction(identifier);
            auto it = parameters_.find(toUpperCopy(identifier));
            if (it == parameters_.end()) {
                throw runtime_error(".PARAM 引用了未定义参数: " + identifier);
            }
            return it->second;
        }

        char* end = nullptr;
        const char* begin = text_.c_str() + position_;
        strtod(begin, &end);
        if (end == begin) {
            throw runtime_error(".PARAM 表达式缺少数值: " + text_);
        }
        position_ += static_cast<size_t>(end - begin);
        while (position_ < text_.size() &&
               isalpha(static_cast<unsigned char>(text_[position_]))) ++position_;
        return parseValue(text_.substr(static_cast<size_t>(begin - text_.c_str()),
                                       position_ - static_cast<size_t>(begin - text_.c_str())));
    }

    const string text_;
    const ParameterMap& parameters_;
    size_t position_ = 0;
};

double evaluateExpression(const string& text, const ParameterMap& parameters) {
    return ExpressionParser(text, parameters).parse();
}

bool expressionNeedsEvaluation(const string& text, const ParameterMap& parameters) {
    string expression = stripExpressionDelimiters(text);
    if (expression.empty()) return false;
    if (expression != text) return true;
    for (char c : expression) {
        if (c == '*' || c == '/' || c == '(' || c == ')' || c == '{' || c == '}') {
            return true;
        }
    }
    // "1e-3" is parsed safely by ExpressionParser too; a bare identifier must
    // be looked up only when it actually names a declared parameter.
    return parameters.find(toUpperCopy(expression)) != parameters.end();
}

string substituteExpression(const string& token, const ParameterMap& parameters) {
    if (!expressionNeedsEvaluation(token, parameters)) return token;
    return numericText(evaluateExpression(token, parameters));
}

string substituteParameterToken(const string& token, const ParameterMap& parameters) {
    size_t equal = token.find('=');
    if (equal == string::npos) return substituteExpression(token, parameters);
    string key = token.substr(0, equal + 1);
    return key + substituteExpression(token.substr(equal + 1), parameters);
}

void applyParametersToElement(Element& element, const ParameterMap& parameters) {
    bool waveformStart = false;
    if (!element.valueText.empty()) {
        string waveform = toUpperCopy(element.valueText);
        waveformStart = waveform == "PULSE" || waveform == "SIN" || waveform == "PWL" ||
                        waveform.rfind("PULSE(", 0) == 0 ||
                        waveform.rfind("SIN(", 0) == 0 ||
                        waveform.rfind("PWL(", 0) == 0;
        if (!waveformStart) {
            element.valueText = substituteExpression(element.valueText, parameters);
        }
        if (hasNumberPrefix(element.valueText)) element.value = parseValue(element.valueText);
    }
    if (waveformStart) {
        // 保留 PULSE(...)/SIN(...)/PWL(...) 的括号供波形层拆分，同时替换
        // 独立成 token 的 {parameter} 或 'expression'。lab 当前波形均为
        // 常数，但这使 .PARAM 对波形参数同样有效。
        for (string& parameter : element.params) {
            if (parameter.find('{') != string::npos || parameter.find('\'') != string::npos) {
                parameter = substituteExpression(parameter, parameters);
            }
        }
        return;
    }
    // .MODEL 的括号会在语义层统一拆开；这里若逐 token 求值会把 "VA=50)"
    // 错当成不完整表达式。器件模型参数本身保持原样交由该层处理。
    if (element.name == ".MODEL" || element.name == ".PRINT" ||
        element.name == ".PROBE") return;
    for (string& parameter : element.params) {
        parameter = substituteParameterToken(parameter, parameters);
    }
}

void assignParameters(const Element& directive, ParameterMap& parameters) {
    for (const string& token : directive.params) {
        size_t equal = token.find('=');
        if (equal == string::npos) {
            throw runtime_error(".PARAM 需要 name=value: " + directive.rawLine);
        }
        string name = toUpperCopy(trim(token.substr(0, equal)));
        if (name.empty()) throw runtime_error(".PARAM 参数名为空: " + directive.rawLine);
        parameters[name] = evaluateExpression(token.substr(equal + 1), parameters);
    }
}

struct SubcircuitDefinition {
    string name;
    vector<string> pins;
    ParameterMap defaults;
    vector<Element> body;
};

SubcircuitDefinition parseSubcircuitHeader(const Element& header,
                                           const ParameterMap& globals) {
    if (header.params.empty()) {
        throw runtime_error(".SUBCKT 缺少名称: " + header.rawLine);
    }
    SubcircuitDefinition definition;
    definition.name = toUpperCopy(header.params.front());
    definition.defaults = globals;
    bool parameterSection = false;
    for (size_t i = 1; i < header.params.size(); ++i) {
        const string& token = header.params[i];
        if (toUpperCopy(token) == "PARAMS:") {
            parameterSection = true;
            continue;
        }
        if (parameterSection || token.find('=') != string::npos) {
            size_t equal = token.find('=');
            if (equal == string::npos) {
                throw runtime_error(".SUBCKT 参数需要 name=value: " + header.rawLine);
            }
            string key = toUpperCopy(token.substr(0, equal));
            definition.defaults[key] = evaluateExpression(token.substr(equal + 1), definition.defaults);
        } else {
            definition.pins.push_back(token);
        }
    }
    return definition;
}

string mappedNode(const string& node, const map<string, string>& pinMap,
                  const string& instancePath) {
    auto mapped = pinMap.find(toUpperCopy(node));
    if (mapped != pinMap.end()) return mapped->second;
    if (isGroundNode(node)) return "0";
    if (instancePath.empty()) return node;
    return "@" + instancePath + ":" + node;
}

void expandElements(const vector<Element>& input,
                    const map<string, SubcircuitDefinition>& definitions,
                    ParameterMap parameters,
                    const map<string, string>& pinMap,
                    const string& instancePath,
                    vector<Element>& output,
                    set<string>& expansionStack) {
    for (const Element& original : input) {
        if (original.name == ".PARAM") {
            assignParameters(original, parameters);
            continue;
        }
        if (original.type == 'X') {
            auto definitionIt = definitions.find(toUpperCopy(original.modelName));
            if (definitionIt == definitions.end()) {
                throw runtime_error(original.name + " 引用了未定义的 .SUBCKT: " + original.modelName);
            }
            const SubcircuitDefinition& definition = definitionIt->second;
            if (original.nodes.size() != definition.pins.size()) {
                throw runtime_error(original.name + " 的端口数与 .SUBCKT " +
                                    definition.name + " 不一致");
            }
            string childPath = instancePath.empty() ? original.name :
                               instancePath + "/" + original.name;
            string stackKey = definition.name;
            if (!expansionStack.insert(stackKey).second) {
                throw runtime_error("检测到递归 .SUBCKT 实例: " + childPath);
            }
            ParameterMap childParameters = parameters;
            for (const auto& defaultValue : definition.defaults) {
                if (childParameters.find(defaultValue.first) == childParameters.end()) {
                    childParameters[defaultValue.first] = defaultValue.second;
                }
            }
            for (const string& token : original.params) {
                if (toUpperCopy(token) == "PARAMS:") continue;
                size_t equal = token.find('=');
                if (equal == string::npos) {
                    throw runtime_error(original.name + " 的子电路参数需要 name=value: " + token);
                }
                childParameters[toUpperCopy(token.substr(0, equal))] =
                    evaluateExpression(token.substr(equal + 1), parameters);
            }
            map<string, string> childPinMap;
            for (size_t i = 0; i < definition.pins.size(); ++i) {
                childPinMap[toUpperCopy(definition.pins[i])] =
                    mappedNode(original.nodes[i], pinMap, instancePath);
            }
            expandElements(definition.body, definitions, childParameters, childPinMap,
                           childPath, output, expansionStack);
            expansionStack.erase(stackKey);
            continue;
        }

        Element expanded = original;
        for (string& node : expanded.nodes) node = mappedNode(node, pinMap, instancePath);
        if (!instancePath.empty() && expanded.type != '.') {
            expanded.name += "@" + instancePath;
            if (!expanded.controlName.empty()) expanded.controlName += "@" + instancePath;
        }
        applyParametersToElement(expanded, parameters);
        output.push_back(std::move(expanded));
    }
}

} // namespace

void preprocessNetlist(list<Element>& circuit) {
    vector<Element> raw(circuit.begin(), circuit.end());
    map<string, SubcircuitDefinition> definitions;
    vector<Element> topLevel;
    ParameterMap globalParameters;

    // 第一遍只识别结构和顶层参数，所有 .SUBCKT 内容都先从主网表移出。
    for (size_t i = 0; i < raw.size(); ++i) {
        const Element& element = raw[i];
        if (element.name == ".PARAM") {
            assignParameters(element, globalParameters);
            topLevel.push_back(element);
            continue;
        }
        if (element.name != ".SUBCKT") {
            topLevel.push_back(element);
            continue;
        }
        SubcircuitDefinition definition = parseSubcircuitHeader(element, globalParameters);
        bool foundEnd = false;
        for (++i; i < raw.size(); ++i) {
            if (raw[i].name == ".ENDS") {
                foundEnd = true;
                break;
            }
            definition.body.push_back(raw[i]);
        }
        if (!foundEnd) throw runtime_error(".SUBCKT 缺少 .ENDS: " + definition.name);
        if (!definitions.emplace(definition.name, std::move(definition)).second) {
            throw runtime_error("重复定义 .SUBCKT: " + element.params.front());
        }
    }

    vector<Element> flattened;
    set<string> expansionStack;
    expandElements(topLevel, definitions, globalParameters, {}, "", flattened, expansionStack);
    circuit.assign(flattened.begin(), flattened.end());
}

void parseNetlist(istream& input, list<Element>& circuit) {
    list<Element> raw;
    parseRawNetlist(input, raw);
    preprocessNetlist(raw);
    circuit.splice(circuit.end(), raw);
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

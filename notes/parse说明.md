# nonlinear parse / MNA 说明

这份笔记带着代码读：

```text
component/dc/nonlinear/src/nonlinear_parse.h
component/dc/nonlinear/src/nonlinear_parse.cpp
component/dc/nonlinear/src/nonlinear_mna.h
component/dc/nonlinear/src/nonlinear_mna.cpp
```

目标不是一次背完 C++，而是看懂这两层在 nonlinear solver 里负责什么。

## 1. 总体位置

已有的 linear parser 会把网表读成：

```cpp
std::list<Element> circuit;
```

每个 `Element` 只保存文本层信息：

```text
name/type/nodes/modelName/value/params
```

比如：

```spice
D1 out 0 DMOD AREA=2
.MODEL DMOD D IS=1e-14 N=1
M1 d g s b NM W=10u L=1u
.MODEL NM NMOS KP=20u VTO=0.7
```

linear parser 不知道 diode/MOS 模型公式，也不负责把 `IS=1e-14` 填进 device struct。

所以 nonlinear 多了两层：

```text
nonlinear_parse:
  从 Element 列表中提取 .MODEL 和实例参数
  生成 DiodeModelParams / Mos1ModelParams

nonlinear_mna:
  给定当前迭代点 x
  调用 device linearize
  把 companion model stamp 到本轮 MNA
```

对应 solver 以后会这样用：

```cpp
std::list<Element> circuit;
parseNetlist(input, circuit);

NonlinearModelLibrary models = buildNonlinearModelLibrary(circuit);
CircuitIndex index = buildCircuitIndex(circuit);
std::vector<double> x(index.variableNames.size(), 0.0);

for (int iter = 0; iter < maxIter; iter++) {
    MnaSystem system = generateNonlinearMnaForIteration(circuit, index, models, x);
    DenseMatrix A = sparseToDense(system.A);
    std::vector<double> xNext = solveByGaussRowPivoting(A, system.b);
    ...
}
```

注意这个结构：

```text
index 固定
models 固定
x 每轮变化
MnaSystem 每轮新建
```

## 2. C++ 头文件和源文件

我们把声明放在 `.h`，实现放在 `.cpp`。

头文件像菜单：

```cpp
NonlinearModelLibrary buildNonlinearModelLibrary(const std::list<Element>& circuit);
```

它告诉别的文件：

```text
有这个函数
参数是什么
返回什么
```

源文件才写函数里面具体怎么做。

这种拆法的原因是：别的 `.cpp` 只需要 include 头文件，就知道函数怎么调用。真正的函数实现会在编译链接时和其他 `.cpp` 合在一起。

## 3. include guard

`nonlinear_parse.h` 开头：

```cpp
#ifndef LSPICE_NONLINEAR_PARSE_H
#define LSPICE_NONLINEAR_PARSE_H
...
#endif
```

这是 include guard，意思是：

```text
如果这个头文件还没有被包含过，就包含它；
如果已经包含过，就跳过。
```

避免一个头文件被重复 include 后出现重复定义。

## 4. nonlinear_parse.h

### 4.1 include

```cpp
#include <list>
#include <map>
#include <string>
```

这些是 C++ 标准库：

```text
list   链表
map    字典 / 映射表
string 字符串
```

```cpp
#include "../../../device/diode_model.h"
#include "../../../device/mos1_model.h"
#include "../../linear/src/parse.h"
```

这些是项目自己的头文件。

`../../../` 是相对路径，表示从当前文件所在目录往上走。

### 4.2 NonlinearModelLibrary

```cpp
struct NonlinearModelLibrary {
    std::map<std::string, device::DiodeModelParams> diodeModels;
    std::map<std::string, device::Mos1ModelParams> mos1Models;
};
```

`struct` 是结构体。这里定义了一个“模型库”。

`std::map<K, V>` 可以理解成字典：

```text
key -> value
```

这里：

```cpp
std::map<std::string, device::DiodeModelParams>
```

意思是：

```text
用 string 作为 key
用 DiodeModelParams 作为 value
```

例如 `.MODEL DMOD D IS=1e-14` 会进入：

```text
diodeModels["DMOD"] = DiodeModelParams{...}
```

MOS 模型类似：

```text
mos1Models["NM"] = Mos1ModelParams{...}
```

`device::DiodeModelParams` 里的 `device::` 是命名空间。它表示这个类型定义在 `namespace device { ... }` 里面，避免和别的同名类型冲突。

### 4.3 函数声明

```cpp
NonlinearModelLibrary buildNonlinearModelLibrary(const std::list<Element>& circuit);
```

拆开：

```text
返回值: NonlinearModelLibrary
函数名: buildNonlinearModelLibrary
参数:   const std::list<Element>& circuit
```

`const std::list<Element>&` 的意思：

```text
传入 circuit 的只读引用
不复制整条链表
函数里也不能改它
```

下面两个函数：

```cpp
device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models);
device::Mos1ModelParams mos1ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models);
```

作用是：

```text
给一个 D 元件 Element，加上它引用的 .MODEL 参数和实例参数，返回最终参数
给一个 M 元件 Element，加上它引用的 .MODEL 参数和实例参数，返回最终参数
```

为什么不直接返回引用？

因为实例参数会修改模型，比如：

```spice
D1 out 0 DMOD AREA=2
```

`AREA=2` 应该只影响 D1，不应该把模型库里的 `DMOD` 永久改掉。所以函数内部会复制一份 model，然后对副本应用实例参数，最后返回副本。

## 5. nonlinear_parse.cpp 顶部

```cpp
#include "nonlinear_parse.h"
```

源文件先 include 自己的头文件。这样如果头文件声明和源文件实现不一致，编译器更容易发现。

```cpp
#include <stdexcept>
#include <string>
#include <vector>
```

这里用到：

```text
std::runtime_error  抛出错误
std::string         字符串
std::vector         动态数组
```

```cpp
using namespace std;
```

这句让代码里可以写：

```cpp
string
vector
map
```

而不用每次都写：

```cpp
std::string
std::vector
std::map
```

第一版学习时可以接受。大型项目里有时会避免在头文件里这么写；这里是在 `.cpp` 里，用起来问题不大。

## 6. 匿名 namespace

```cpp
namespace {
    ...
}
```

这是匿名 namespace。里面的函数只在这个 `.cpp` 文件内部可见。

可以理解成 C 里的 `static` helper 函数：

```text
这些函数是 nonlinear_parse.cpp 自己用的工具
别的文件不应该直接调用
```

比如：

```cpp
cleanToken
splitParamToken
collectNamedParams
hasParam
paramValue
```

它们都是内部小工具，所以放在匿名 namespace。

## 7. cleanToken

```cpp
string cleanToken(string token) {
    while (!token.empty() &&
           (token.front() == '(' || token.front() == ',')) {
        token.erase(token.begin());
    }

    while (!token.empty() &&
           (token.back() == ')' || token.back() == ',')) {
        token.pop_back();
    }

    return token;
}
```

这个函数清理 token 前后的括号和逗号。

比如：

```text
"(IS=1e-14" -> "IS=1e-14"
"N=1)"      -> "N=1"
"KP=20u,"   -> "KP=20u"
```

语法点：

```cpp
string cleanToken(string token)
```

这里参数不是引用，而是直接传值。也就是函数会拿到一份副本。函数内部随便改 `token`，不会影响外面的原字符串。

```cpp
token.empty()
```

判断字符串是否为空。

```cpp
token.front()
```

取第一个字符。

```cpp
token.back()
```

取最后一个字符。

```cpp
token.erase(token.begin())
```

删除第一个字符。

```cpp
token.pop_back()
```

删除最后一个字符。

为什么 while 里要先判断 `!token.empty()`？

因为如果字符串已经空了，再调用 `front()` 或 `back()` 会出错。

## 8. splitParamToken

```cpp
bool splitParamToken(const string& token, string& key, string& value)
```

这个函数把：

```text
"IS=1e-14"
```

拆成：

```text
key   = "IS"
value = "1e-14"
```

返回 `true` 表示拆成功，返回 `false` 表示这个 token 不是 `key=value` 形式。

参数语法：

```cpp
const string& token
```

只读引用，不复制。

```cpp
string& key, string& value
```

可修改引用。函数会把拆出来的结果写到调用者传进来的 `key` 和 `value` 里。

这很像 C 里用指针输出多个结果。

核心代码：

```cpp
size_t equalPos = cleaned.find('=');
if (equalPos == string::npos) {
    return false;
}
```

`find('=')` 找等号位置。

`string::npos` 表示“没找到”。

```cpp
key = toUpperCopy(cleaned.substr(0, equalPos));
value = cleaned.substr(equalPos + 1);
```

`substr(start, count)` 取子串。

这里把 key 转成大写，是为了让：

```text
is=1e-14
IS=1e-14
Is=1e-14
```

都被当成同一个参数 `IS`。

## 9. collectNamedParams

```cpp
map<string, string> collectNamedParams(const vector<string>& tokens, size_t first)
```

这个函数从一串 token 里收集所有 `key=value` 参数。

例如输入：

```text
["DMOD", "D", "IS=1e-14", "N=1"]
```

如果 `first = 2`，返回：

```text
params["IS"] = "1e-14"
params["N"]  = "1"
```

语法点：

```cpp
map<string, string> params;
```

创建一个空字典。

```cpp
for (size_t i = first; i < tokens.size(); i++)
```

普通 for 循环。`size_t` 是 C++ 里常用来表示数组下标/长度的无符号整数类型。

```cpp
params[key] = value;
```

map 的写法。意思是：

```text
把 key 对应的 value 设置为 value
```

如果 key 原来不存在，会自动创建。

如果 key 已经存在，会覆盖旧值。

## 10. hasParam 和 paramValue

```cpp
bool hasParam(const map<string, string>& params, const string& key) {
    return params.find(key) != params.end();
}
```

`map.find(key)` 查找 key。

```text
找到了: 返回指向该元素的 iterator
没找到: 返回 params.end()
```

所以：

```cpp
params.find(key) != params.end()
```

就是“存在这个参数”。

```cpp
double paramValue(const map<string, string>& params, const string& key)
```

这个函数取出字符串参数并转成 double。

```cpp
auto it = params.find(key);
```

`auto` 让编译器自动推断类型。这里 `it` 是 map iterator。

如果没找到：

```cpp
throw runtime_error("缺少参数: " + key);
```

`throw` 是抛出异常。后面的 solver 主程序可以用 `try/catch` 捕获，打印错误并退出。

找到后：

```cpp
return parseValue(it->second);
```

`it->second` 是 map 里这个 key 对应的 value。

map 每个元素可以理解成：

```cpp
pair<key, value>
```

所以：

```text
it->first   key
it->second  value
```

`parseValue` 是 linear parser 里已有的函数，支持 `10k`、`20u`、`1e-14` 这类 SPICE 数值。

## 11. applyDiodeParams

```cpp
void applyDiodeParams(device::DiodeModelParams& model,
                      const map<string, string>& params)
```

这个函数把一组参数写进 diode model。

`model` 是可修改引用：

```cpp
device::DiodeModelParams& model
```

所以函数里：

```cpp
model.is = paramValue(params, "IS");
```

会真的修改外面的 model。

代码结构很直接：

```cpp
if (hasParam(params, "IS")) {
    model.is = paramValue(params, "IS");
}
```

意思是：

```text
如果用户写了 IS，就覆盖默认值；
如果没写，就保留 DiodeModelParams 里的默认值。
```

目前支持：

```text
IS
N
BV
GMIN
```

## 12. applyMosParams

MOS 参数类似，只是字段更多。

```cpp
void applyMosParams(device::Mos1ModelParams& model,
                    const map<string, string>& params)
```

如果有：

```spice
.MODEL PM PMOS KP=20u VTO=-0.7
```

外层 `buildNonlinearModelLibrary` 会先根据 `PMOS` 设置：

```cpp
model.type = -1;
```

这里还额外支持：

```cpp
TYPE=PMOS
TYPE=NMOS
```

所以如果模型类型写得泛一点，也可以用 TYPE 参数指定。

MOS 支持的主要参数：

```text
KP      -> model.kp
VTO/VT0 -> model.vto
LAMBDA  -> model.lambda
GAMMA   -> model.gamma
PHI     -> model.phi
IS/JS   -> sourceSatCur 和 drainSatCur
N       -> junction emission factor
W       -> width
L       -> length
GMIN    -> gmin
```

注意：

```cpp
if (hasParam(params, "IS")) {
    double is = paramValue(params, "IS");
    model.sourceSatCur = is;
    model.drainSatCur = is;
}
```

这里把同一个 `IS` 同时给 source-bulk 和 drain-bulk 结。完整 ngspice 会考虑面积、周长、结电流密度等；第一版先用一个紧凑参数。

## 13. 实例参数：model 和 instance 的关系

SPICE 里 `.MODEL` 是模型公共参数，实例参数是某个元件自己的参数。

例如：

```spice
.MODEL DMOD D IS=1e-14
D1 a 0 DMOD AREA=2
D2 b 0 DMOD AREA=5
```

`DMOD` 是公共模型。

`D1` 的最终 `IS` 应该是：

```text
1e-14 * 2
```

`D2` 的最终 `IS` 应该是：

```text
1e-14 * 5
```

所以不能直接修改模型库里的 `DMOD`。应该：

```text
从模型库复制一份
把实例参数应用到副本
返回副本
```

这就是 `diodeParamsForInstance` 的做法。

## 14. applyDiodeInstanceParams

```cpp
void applyDiodeInstanceParams(device::DiodeModelParams& model,
                              const Element& diode)
```

先收集实例 token 里的 `key=value`：

```cpp
map<string, string> params = collectNamedParams(diode.params, 0);
```

然后允许实例直接覆盖模型参数：

```cpp
applyDiodeParams(model, params);
```

这让下面写法也有效：

```spice
D1 out 0 DMOD IS=2e-14
```

然后处理面积：

```cpp
double area = 1.0;
if (hasParam(params, "AREA")) {
    area = paramValue(params, "AREA");
} else if (!diode.params.empty()) {
    string first = cleanToken(diode.params.front());
    if (first.find('=') == string::npos && !first.empty()) {
        area = parseValue(first);
    }
}
```

支持两种 SPICE 风格：

```spice
D1 a b DMOD AREA=2
D1 a b DMOD 2
```

最后：

```cpp
if (hasParam(params, "M")) {
    area *= paramValue(params, "M");
}
model.is *= area;
```

`M` 是并联倍数。第一版中直接把它乘到 `IS` 上。

## 15. applyMosInstanceParams

```cpp
void applyMosInstanceParams(device::Mos1ModelParams& model,
                            const Element& mos)
```

MOS 实例参数里最重要的是：

```spice
M1 d g s b NM W=10u L=1u
```

所以这里复用 `applyMosParams`，让实例上的 `W/L` 覆盖模型默认值。

```cpp
if (hasParam(params, "M")) {
    model.width *= paramValue(params, "M");
}
```

第一版用 `width *= M` 表示并联多个同尺寸 MOS。因为 MOS 电流近似和 `W/L` 成正比，乘宽度是自然做法。

## 16. buildNonlinearModelLibrary

```cpp
NonlinearModelLibrary buildNonlinearModelLibrary(const list<Element>& circuit)
```

这个函数扫描整个 netlist，找 `.MODEL`。

```cpp
NonlinearModelLibrary library;
```

创建空模型库。

```cpp
for (const Element& e : circuit) {
```

范围 for。意思是遍历链表里的每个 Element。

`const Element& e` 表示：

```text
不复制 Element
不允许修改 Element
```

判断是不是 `.MODEL`：

```cpp
if (e.type != '.' || e.name != ".MODEL") {
    continue;
}
```

`continue` 表示跳过本轮循环，继续看下一个元件。

这里用了逻辑或 `||`：

```text
如果 type 不是点命令，或者 name 不是 .MODEL，就不是模型语句
```

检查参数够不够：

```cpp
if (e.params.size() < 2) {
    throw runtime_error(".MODEL 语句缺少模型名或模型类型: " + e.rawLine);
}
```

`.MODEL` 至少需要：

```spice
.MODEL 模型名 模型类型
```

比如：

```spice
.MODEL DMOD D
```

接着：

```cpp
string modelName = toUpperCopy(cleanToken(e.params[0]));
string modelType = toUpperCopy(cleanToken(e.params[1]));
map<string, string> params = collectNamedParams(e.params, 2);
```

例如：

```spice
.MODEL DMOD D IS=1e-14 N=1
```

解析后：

```text
modelName = "DMOD"
modelType = "D"
params["IS"] = "1e-14"
params["N"] = "1"
```

如果是 diode：

```cpp
device::DiodeModelParams model;
applyDiodeParams(model, params);
library.diodeModels[modelName] = model;
```

`device::DiodeModelParams model;` 会创建一个带默认值的 model。

再把用户写的参数覆盖进去。

最后放到 map 里。

如果是 MOS：

```cpp
device::Mos1ModelParams model;
if (modelType == "PMOS") {
    model.type = -1;
} else {
    model.type = 1;
}
applyMosParams(model, params);
library.mos1Models[modelName] = model;
```

## 17. diodeParamsForInstance

```cpp
device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models)
```

功能：

```text
给 D1 这种具体二极管实例，返回它最终应该使用的参数
```

第一步：拿到模型名。

```cpp
string modelName = toUpperCopy(diode.modelName);
```

第二步：在模型库中查找。

```cpp
auto it = models.diodeModels.find(modelName);
if (it == models.diodeModels.end()) {
    throw runtime_error(...);
}
```

第三步：复制模型参数。

```cpp
device::DiodeModelParams params = it->second;
```

这是关键：这里是复制，不是引用。

然后：

```cpp
applyDiodeInstanceParams(params, diode);
return params;
```

实例参数只修改副本。

MOS 的 `mos1ParamsForInstance` 同理。

## 18. nonlinear_mna.h

MNA 这层的头文件定义 solver 后面要调用的接口。

```cpp
struct NonlinearMnaOptions {
    double temperature = 300.0;
};
```

这是选项结构体。现在只有温度，后面可以加：

```text
gmin
damping flag
debug flag
```

目前默认 300K。

### 18.1 valueAtNode

```cpp
double valueAtNode(const CircuitIndex& index,
                   const std::vector<double>& x,
                   const std::string& nodeName);
```

作用：

```text
从当前迭代解 x 中取某个节点电压
如果节点是地，返回 0
```

为什么需要它？

device linearize 需要当前端电压：

```cpp
vp, vm
vd, vg, vs, vb
```

而 solver 保存的是一个向量：

```cpp
x[0], x[1], x[2], ...
```

所以要通过 `CircuitIndex` 把节点名查成下标。

### 18.2 stampDiodeCompanion / stampMos1Companion

这两个函数做单个非线性器件 stamp：

```cpp
stampDiodeCompanion(...)
stampMos1Companion(...)
```

参数很多，按角色分：

```text
index: 当前固定变量编号
A,b:   本轮 MNA 矩阵和 RHS，要被函数修改
Element: 网表里的这个元件
params:  已经解析好的 device 参数
x:       当前迭代点
temperature: 温度
```

注意 `SparseMatrix& A` 和 `std::vector<double>& b` 是可修改引用。stamp 函数就是要往里面加东西。

### 18.3 generateNonlinearMnaForIteration

```cpp
MnaSystem generateNonlinearMnaForIteration(
    const std::list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const std::vector<double>& x,
    const NonlinearMnaOptions& options = {});
```

这是目前最核心的接口。

它表示：

```text
给我固定 index、模型库、当前迭代点 x；
我生成这一轮的 A,b。
```

`options = {}` 是默认参数。意思是如果调用者不传 options，就用默认构造的 `NonlinearMnaOptions`，也就是 temperature=300。

## 19. nonlinear_mna.cpp 内部 helper

```cpp
namespace {
    ...
}
```

同样是匿名 namespace，里面函数只给这个文件自己用。

### 19.1 checkSolutionSize

```cpp
void checkSolutionSize(const CircuitIndex& index, const vector<double>& x) {
    if (x.size() != index.variableNames.size()) {
        throw runtime_error("当前迭代解向量长度和 MNA index 不一致");
    }
}
```

`x` 的长度必须和未知量个数一致。

如果 index 有 5 个未知量：

```text
V(IN), V(OUT), I(V1), ...
```

那么 `x.size()` 必须是 5。

否则后面 `x[node]` 可能越界。

### 19.2 stampTwoTerminalConductance

```cpp
void stampTwoTerminalConductance(SparseMatrix& A, int p, int m, double g)
```

二端电导 stamp：

```text
A(p,p) +=  g
A(p,m) += -g
A(m,p) += -g
A(m,m) +=  g
```

它和 resistor stamp 是同一个形式。

二极管 companion 里的 `gd` 就用它 stamp。

### 19.3 stampCurrentSource

```cpp
void stampCurrentSource(vector<double>& b, int p, int m, double current)
```

当前约定：

```text
电流源 current 从 p 流向 m

b(p) += -current
b(m) +=  current
```

这和 linear 的独立电流源 stamp 保持一致。

二极管 companion 里的 `ieq` 就是一个从 anode 到 cathode 的等效电流源。

## 20. valueAtNode 实现

```cpp
double valueAtNode(const CircuitIndex& index,
                   const vector<double>& x,
                   const string& nodeName) {
    checkSolutionSize(index, x);
    int node = lookupNodeIndex(index, nodeName);
    if (node < 0) {
        return 0.0;
    }
    return x[node];
}
```

流程：

```text
检查 x 长度
把 nodeName 查成矩阵下标
如果是地节点，lookup 返回 -1，于是电压是 0
否则返回 x[node]
```

语法点：

```cpp
return x[node];
```

`vector` 可以像数组一样用 `[]` 访问。

## 21. diode companion stamp

```cpp
void stampDiodeCompanion(...)
```

先检查节点数：

```cpp
if (diode.nodes.size() < 2) {
    throw runtime_error(diode.name + " 缺少二极管节点");
}
```

再取 MNA 下标：

```cpp
int p = nodeOf(index, diode, 0);
int m = nodeOf(index, diode, 1);
```

`nodeOf` 返回矩阵下标；如果节点是地，返回 -1。

再取当前迭代点的实际节点电压：

```cpp
double vp = valueAtNode(index, x, diode.nodes[0]);
double vm = valueAtNode(index, x, diode.nodes[1]);
```

调用 device：

```cpp
device::DiodeLinearization lin =
    device::linearizeDiode(vp, vm, params, temperature);
```

这里 `lin` 里有：

```text
vd = vp - vm
id = f(vd)
gd = df/dvd
ieq = id - gd*vd
```

companion model：

```text
i_next = gd * (vp_next - vm_next) + ieq
```

所以 stamp：

```cpp
stampTwoTerminalConductance(A, p, m, lin.gd);
stampCurrentSource(b, p, m, lin.ieq);
```

这就是二极管伴随模型完整进入 MNA。

## 22. MOS companion stamp

MOS 稍微复杂，因为它是四端器件。

```cpp
int d = nodeOf(index, mos, 0);
int g = nodeOf(index, mos, 1);
int s = nodeOf(index, mos, 2);
int bulk = nodeOf(index, mos, 3);
```

网表顺序：

```spice
Mname drain gate source bulk model ...
```

所以节点 0/1/2/3 分别是：

```text
d, g, s, bulk
```

取当前电压：

```cpp
double vd = valueAtNode(index, x, mos.nodes[0]);
double vg = valueAtNode(index, x, mos.nodes[1]);
double vs = valueAtNode(index, x, mos.nodes[2]);
double vb = valueAtNode(index, x, mos.nodes[3]);
```

调用 device：

```cpp
device::Mos1Linearization lin =
    device::linearizeMos1(vd, vg, vs, vb, params, temperature);
```

`lin` 里最重要的是：

```text
mode
gm, gds, gmb
gbs, gbd
ceqbs, ceqbd
cdreq
```

这里的 stamp 按 ngspice `MOS1load` 的 DC 部分写。

### 22.1 normal / reverse mode

```cpp
int xnrm = lin.mode >= 0 ? 1 : 0;
int xrev = lin.mode >= 0 ? 0 : 1;
double gmSign = static_cast<double>(xnrm - xrev);
```

这是条件运算符：

```cpp
condition ? value_if_true : value_if_false
```

如果 normal mode：

```text
xnrm = 1
xrev = 0
gmSign = +1
```

如果 reverse mode：

```text
xnrm = 0
xrev = 1
gmSign = -1
```

ngspice 用 `xnrm/xrev` 控制 gm/gmb 应该落在哪些矩阵位置。

`static_cast<double>(...)` 是显式类型转换，把 int 转成 double。

### 22.2 RHS stamp

```cpp
addToRhs(b, bulk, -(lin.ceqbs + lin.ceqbd));
addToRhs(b, d, lin.ceqbd - lin.cdreq);
addToRhs(b, s, lin.cdreq + lin.ceqbs);
```

这三行来自 MOS1load：

```text
b(bulk) += -(ceqbs + ceqbd)
b(drain) += ceqbd - cdreq
b(source) += cdreq + ceqbs
```

现在第一版没有 gate capacitance，所以 gate RHS 没有贡献。

### 22.3 矩阵 stamp

bulk 结二极管贡献：

```cpp
addToMatrix(A, bulk, bulk, lin.gbd + lin.gbs);
addToMatrix(A, bulk, d, -lin.gbd);
addToMatrix(A, bulk, s, -lin.gbs);
```

这对应 bulk-drain 和 bulk-source 两个二极管 conductance。

drain 行：

```cpp
addToMatrix(A, d, d,
            lin.gds + lin.gbd + xrev * (lin.gm + lin.gmb));
addToMatrix(A, d, g, gmSign * lin.gm);
addToMatrix(A, d, bulk, -lin.gbd + gmSign * lin.gmb);
addToMatrix(A, d, s,
            -lin.gds - xnrm * (lin.gm + lin.gmb));
```

source 行：

```cpp
addToMatrix(A, s, s,
            lin.gds + lin.gbs + xnrm * (lin.gm + lin.gmb));
addToMatrix(A, s, g, -gmSign * lin.gm);
addToMatrix(A, s, bulk, -lin.gbs - gmSign * lin.gmb);
addToMatrix(A, s, d,
            -lin.gds - xrev * (lin.gm + lin.gmb));
```

这就是 MOS companion model 的 Jacobian 局部贡献。

如果只看 normal NMOS，直觉上是：

```text
gds 是 drain-source 电导
gm  是 gate 控制 drain/source 电流
gmb 是 bulk 控制 drain/source 电流
gbs/gbd 是两个体二极管电导
```

reverse mode 下，effective drain/source 互换，所以矩阵位置跟着变。`xnrm/xrev/gmSign` 就是处理这个符号切换。

## 23. stampNonlinearCompanions

```cpp
void stampNonlinearCompanions(...)
```

遍历所有元件：

```cpp
for (const Element& e : circuit) {
    if (e.type == 'D') {
        ...
    } else if (e.type == 'M') {
        ...
    }
}
```

如果是二极管：

```cpp
device::DiodeModelParams params = diodeParamsForInstance(e, models);
stampDiodeCompanion(...);
```

如果是 MOS：

```cpp
device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
stampMos1Companion(...);
```

这一步连接了 parse 和 MNA：

```text
Element + model library
  -> instance params
  -> device linearize
  -> companion stamp
```

## 24. generateNonlinearMnaForIteration

```cpp
MnaSystem generateNonlinearMnaForIteration(...)
```

这是 solver 后面每轮调用的函数。

```cpp
checkSolutionSize(index, x);
```

先保证当前迭代解维度正确。

```cpp
MnaSystem system(index);
```

新建一个空的本轮 MNA 系统。

注意：这里 index 是复制进去的。第一版这样简单可靠。更高级的版本可以让 `MnaSystem` 持有 `const CircuitIndex&`，但那会涉及对象生命周期，先不急。

```cpp
stampLinearCircuit(circuit, system.index, system.A, system.b);
```

每轮重新 stamp 所有线性元件。

```cpp
stampNonlinearCompanions(circuit, system.index, system.A, system.b,
                         models, x, options);
```

按当前 `x` stamp diode/MOS companion。

最后：

```cpp
return system;
```

返回本轮 `A,b`。

这就是：

```text
A^k x^(k+1) = b^k
```

中的 `A^k` 和 `b^k`。

## 25. 当前 parser/MNA 的边界

现在这层是第一版接口，不是完整 SPICE。

已经支持：

```text
.MODEL D
.MODEL NMOS/PMOS/MOS/MOS1
D instance AREA/M
M instance W/L/M
每轮 diode companion stamp
每轮 MOS1 companion stamp
```

还没支持：

```text
MOS RD/RS 内部 prime node
完整 ngspice 温度预处理
面积/周长结电流密度的完整缩放
AC/transient 电容
source stepping / gmin stepping
```

这和我们当前阶段一致：先把 DC operating point 的 Newton companion model 跑通。

## 26. 读代码建议

建议按这个顺序读：

```text
1. nonlinear_parse.h
2. NonlinearModelLibrary
3. buildNonlinearModelLibrary
4. diodeParamsForInstance / mos1ParamsForInstance
5. nonlinear_mna.h
6. generateNonlinearMnaForIteration
7. stampDiodeCompanion
8. stampMos1Companion
```

不要一开始陷在 MOS 矩阵 stamp 的每个符号里。先看懂大结构：

```text
.MODEL -> model library
instance -> final params
x -> device linearization
linearization -> A,b
```

之后再专门对照 ngspice 的 `MOS1load` 看 `cdreq/ceqbs/ceqbd/gm/gds/gmb` 的符号。

# C++ 速成笔记：从 C 到 lspice parser

这份笔记只讲我们写 lspice 起步阶段马上会用到的 C++。你已经会 C，所以这里尽量用 C 的概念来类比。

## 1. C++ 比 C 多出来的第一层东西

C++ 可以看成：

```text
C 的基础语法
+ 更好用的字符串 string
+ 自动管理长度的数组 vector
+ 链表 list

+ 输入输出流 iostream
+ 引用 &
+ 构造/析构、类、对象等更大的工具
```

我们现在不急着学完整 C++。写 parser 先掌握这些：

```cpp
string
vector
list
istream / ostream
引用 &
struct
范围 for
const
```

## 2. `string`：不用手动管理 char 数组

C 里常写：

```c
char name[64];
```

C++ 里常写：

```cpp
string name;
```

`string` 会自己管理内存和长度，可以直接赋值、比较、拼接：

```cpp
string a = "R1";
string b = "node";
string c = a + "_" + b;
```

在我们的 parser 里：

```cpp
string line;
getline(input, line);
```

意思是读取一整行文本，放进 `line`。

### 2.1 `string` 常用成员函数

项目代码里高频出现的函数：

**大小与判空**

```cpp
string s = "R1";
s.empty();       // false  — 字符串是否为空
s.size();        // 2     — 字符个数（不含 '\0'）
s.length();      // 2     — 和 size() 完全一样
```

**取首尾字符**

```cpp
string s = "resistor";
s.front();       // 'r'   — 第一个字符
s.back();        // 'r'   — 最后一个字符
```

`front()` 等价于 `s[0]`，`back()` 等价于 `s[s.size()-1]`。但 `front`/`back` 更直观，也不会写错下标。

**取子串**

```cpp
string s = "R1 in out 1k";
s.substr(3);     // "in out 1k"  — 从下标 3 到末尾
s.substr(3, 2);  // "in"         — 从下标 3 开始取 2 个字符
```

在我们的 parser 里：
- `trim` 用 `s.substr(first, last - first)` 取出去掉空白后的部分
- 续行处理用 `noComment.substr(1)` 丢掉 `+` 号

**查找**

```cpp
string s = "R1 in out 1k";
s.find("out");            // 6     — 子串首次出现位置，没找到返回 string::npos
s.find('R');              // 0     — 也可以找单个字符
s.find_first_of(";$%");   // 12    — 找 ";" "$" "%" 中任意一个首次出现的位置
```

`find` vs `find_first_of`：
- `find("ab")` — 找**连续子串** `"ab"`
- `find_first_of("ab")` — 找 `'a'` **或** `'b'`，谁先出现就停谁

**删除与裁剪**

```cpp
string s = "(v1)";
s.erase(s.begin());     // 删除第一个字符 → s 变成 "v1)"
s.pop_back();           // 删除最后一个字符 → s 变成 "v1"

// 配合 while 循环可以去掉首尾的多个字符：
while (s.front() == '(') {
    s.erase(s.begin());      // 去掉开头的 '('
}
while (s.back() == ')') {
    s.pop_back();            // 去掉结尾的 ')'
}
```

`erase(begin())` 和 `pop_back()` 的区别：`erase` 可以删任意位置，`pop_back` 只删最后一个。删头用 `erase(s.begin())`，删尾用 `pop_back()`。

**转 C 字符串**

```cpp
string s = "10k";
s.c_str();   // 返回 const char*，传给 C 函数（如 strtod）
```

### 2.2 `strtod`：读出字符串开头的浮点数

网表数值常带工程后缀，例如 `10k`、`12.5n`。`strtod` 定义在 `<cstdlib>` 中，可以先读出开头的数字，并通过第二个参数告诉我们“读到了哪里”：

```cpp
#include <cstdlib>

string text = "12.5n";
char* end = nullptr;
double base = strtod(text.c_str(), &end);

// base == 12.5
// end 指向 text 中的 'n'
string suffix(end);  // "n"
```

函数签名可以理解为：

```cpp
double strtod(const char* text, char** endptr);
```

`strtod` 在内部扫描 `text`；扫描结束后会把第一个未读取字符的地址写入 `*endptr`。因此调用方需要传入 `&end`：

```cpp
char* end = nullptr;     // 用来接收“停止位置”这个地址
strtod(text.c_str(), &end);
//                    ^^^^ 类型是 char**，让函数能修改 end
```

这不要求函数真的对调用方的 `end` 连续执行 `end++`；它可以使用内部扫描指针，最后一次性把停止位置赋给 `end`。传二级指针的原因是要将一个指针结果写回调用方。

还应检查是否至少读到了一个数字：

```cpp
if (end == text.c_str()) {
    // 没有读到数字，例如 text == "abc"
}
```

在 parser 中，`base` 再乘以由 `suffix` 决定的比例，就能把 `12.5n` 转成对应的 SI 数值。

**清空**

```cpp
s.clear();   // s 变成空字符串 ""
```

**下标访问**

```cpp
string s = "R1";
s[0];        // 'R'
s[1];        // '1'
```

和 C 数组一样用 `[]`，但越界不会自动报错，要注意下标 < `size()`。

### 2.3 速查表

```text
empty()     → 是否为空
size()      → 字符个数
front()     → 首字符
back()      → 尾字符
s[i]        → 第 i 个字符（不检查越界）
substr(pos, n)  → 从 pos 取 n 个字符；n 省略则取到末尾
find(sub)   → 子串/字符位置，找不到返回 string::npos
find_first_of(chars) → chars 中任意字符首次出现的位置
erase(it)   → 删除迭代器指向的字符（删头：s.erase(s.begin())）
pop_back()  → 删除最后一个字符
clear()     → 清空
c_str()     → 转 const char*（传给 C 函数用）
```

## 3. `vector`：自动变长数组

C 里如果节点数量不固定，要么开大数组，要么 `malloc`：

```c
int nodes[4];
```

C++ 里可以用：

```cpp
vector<string> nodes;
nodes.push_back("in");
nodes.push_back("out");
```

`vector<T>` 的意思是：

```text
一个元素类型为 T 的动态数组
```

所以：

```cpp
vector<int> a;        // 动态 int 数组
vector<string> names; // 动态 string 数组
```

常用操作：

```cpp
nodes.push_back("0");   // 末尾加入一个元素
nodes.size();           // 当前元素个数
nodes[0];               // 访问第 0 个元素
```

对 parser 来说，节点应该用 `vector<string>`，因为：

```spice
R1 in out 1k
M1 d g s b nmos W=10u L=1u
```

节点可能是名字，也可能不同元件有不同节点数。

### 3.1 `vector` 常用成员函数速查

`vector` 的元素在一段连续内存中，因此既能像数组一样按下标访问，也能把底层地址
交给需要 `T*` 的 C API。

**创建：**

```cpp
vector<int> a;                 // 空 vector
vector<int> b(3);              // 3 个 0：{0, 0, 0}
vector<int> c(3, 7);           // 3 个 7：{7, 7, 7}
vector<int> d{1, 2, 3};        // 用初值列表创建
vector<int> e = d;             // 复制所有元素
vector<int> f = std::move(d);  // 移动底层存储；d 仍合法但内容未指定
```

**查看大小与容量：**

```cpp
v.empty();      // 是否没有元素，返回 bool
v.size();       // 当前元素数，类型是 size_t
v.capacity();   // 当前已分配、无需再次申请内存即可容纳的元素数
v.reserve(100); // 确保 capacity 至少为 100；不改变 size，不新增元素
v.resize(10);   // 改变元素数：变长时补默认值，变短时删除末尾元素
v.clear();      // 删除全部元素，size 变 0；capacity 通常仍保留
v.shrink_to_fit(); // 请求释放多余 capacity；只是请求，不保证一定执行
```

`size` 是“现在有几个可访问元素”，`capacity` 是“目前预留了多大空间”。例如：

```cpp
vector<double> x;
x.reserve(100); // size == 0, capacity >= 100；不能访问 x[0]
x.resize(100);  // size == 100；现在可以访问 x[0] 到 x[99]
```

**访问元素：**

```cpp
v[i];          // 第 i 个元素；不检查越界
v.at(i);       // 第 i 个元素；越界会抛 out_of_range
v.front();     // 第一个元素；要求非空
v.back();      // 最后一个元素；要求非空
v.data();      // 指向连续底层数组首元素的 T*；要求非空后才能解引用
```

对非空 `v`，下面两者指向同一个首元素：

```cpp
v.data()
&v[0]
```

`.data()` 的用途是对接 C 风格接口。例如 KLU 要求 `int32_t*` / `double*`：

```cpp
int32_t* colPtr = impl_->colPtr.data();
double* numericValues = impl_->values.data();

klu_factor(colPtr, rowIndex, numericValues, symbolic, &common);
```

这里没有复制数组；KLU 在这次调用期间直接读取 vector 的连续内存。

注意 `.data()` 返回的指针不是永久有效。若 vector 发生重新分配，例如可能扩容的
`push_back`、`insert`、`reserve`、`resize`、整体 `assign` 或赋值，旧指针和迭代器都
可能失效。因此 SparseLU 先执行：

```cpp
impl_->values = values;
double* numericValues = impl_->values.data();
```

而不是先取 `.data()` 再给 `impl_->values` 赋新内容。

**末尾增删：**

```cpp
v.push_back(x);       // 在末尾复制一个 x
v.push_back(T{...});  // 在末尾移动临时对象
v.emplace_back(args); // 直接在末尾构造一个 T(args...)
v.pop_back();         // 删除最后一个元素；要求非空
```

多数时候 `push_back` 已足够；当你本来就在构造元素、无需先得到一个独立临时对象时，
再考虑 `emplace_back`。

**中间插入、删除与整体替换：**

```cpp
auto it = v.begin() + 2;   // 指向下标 2 的迭代器
v.insert(it, 99);          // 在该位置前插入 99
v.emplace(it, args...);    // 在该位置直接构造一个元素
v.erase(it);               // 删除该元素
v.erase(first, last);      // 删除范围 [first, last)
v.assign(first, last);     // 丢弃旧内容，复制范围 [first, last)
v.assign(4, 1);            // 丢弃旧内容，变成 {1, 1, 1, 1}
v.swap(other);             // 与另一个同类型 vector 交换底层内容
```

`vector` 适合末尾增删；在中间 `insert/erase` 往往要搬动后面的元素，代价通常是线性的。

**遍历：**

```cpp
for (int& value : v) {          // 修改每个元素
    value *= 2;
}

for (const int& value : v) {    // 只读，不复制
    cout << value;
}

for (auto it = v.begin(); it != v.end(); ++it) {
    // *it 是当前元素
}
```

`begin()/end()` 定义半开区间 `[begin, end)`；`end()` 不指向最后一个元素，而是“最后
一个元素之后”的位置。`cbegin()/cend()` 返回只读迭代器；`rbegin()/rend()` 用于反向遍历。

## 4. `list`：链表

C 里链表通常这样写：

```c
struct Node {
    Element value;
    struct Node *next;
};
```

C++ 标准库已经有链表：

```cpp
list<Element> circuit;
circuit.push_back(e);
```

`list<Element>` 的意思是：

```text
一个存 Element 的双向链表
```

`push_back(e)` 是把元件 `e` 加到链表末尾。

后面遍历元件链表盖 MNA stamp，写起来就是：

```cpp
for (const Element& e : circuit) {
    // stamp e
}
```

## 5. 引用 `&`：给变量起别名

这是你现在最需要看懂的语法：

```cpp
void parseNetlist(istream& input, list<Element>& circuit)
```

里面有两个引用：

```cpp
istream& input
list<Element>& circuit
```

引用可以理解成：

```text
给外面的对象起一个函数里的别名
```

它很像 C 里的指针传参，但用起来更像普通变量。

C 里如果函数要修改外面的变量，常用指针：

```c
void add_one(int *p) {
    *p = *p + 1;
}
```

C++ 可以用引用：

```cpp
void add_one(int& x) {
    x = x + 1;
}
```

调用时：

```cpp
int a = 3;
add_one(a); // a 变成 4
```

不需要写 `&a`，函数里面也不需要写 `*p`。

所以：

```cpp
void parseNetlist(istream& input, list<Element>& circuit)
```

意思是：

```text
input  是外部输入流的别名
circuit 是外部元件链表的别名
parseNetlist 可以直接往外面的 circuit 里 push_back 元件
```

如果没有 `&`：

```cpp
void f(list<Element> circuit)
```

那会复制一整份链表。函数里改的是副本，外面的链表不会变，而且很浪费。

### 5.1 怎么区分 `&` 是引用还是取地址

`&` 在 C++ 里有两个完全不同的用途，判断规则很简单：

```text
& 出现在类型声明里 → 引用（类型的一部分）
& 出现在表达式里   → 取地址（运算符）
```

**引用 —— `&` 紧挨着类型：**

```cpp
int& ref = a;              // int& 是类型：「int 的引用」
void foo(int& x) {}        // 参数声明中，int& 是类型
vector<int>& getVec() {}   // 返回类型中，vector<int>& 是类型
```

**取地址 —— `&` 后面是变量名：**

```cpp
int* ptr = &a;             // 取 a 的地址
strtod(s.c_str(), &end);   // 取 end 指针自己的地址
```

所以可以把引用理解为**修饰数据类型的**。`int` 是普通 int，`int&` 是 int 的引用——它们是不同的类型。而取地址 `&a` 中的 `&` 是运算符，作用在变量上，返回它的地址，和类型无关。

## 6. `const T&`：只读引用

遍历链表时常见：

```cpp
for (const auto& e : circuit) {
    cout << e.name << endl;
}
```

拆开看：

```cpp
auto         让编译器自己推断类型
&            引用，避免复制整个 Element
const        只读，不允许修改 e
```

所以：

```cpp
const auto& e
```

大概等价于：

```cpp
const Element& e
```

意思是：

```text
e 是当前元件的只读引用
不复制元件
也不允许在循环里改元件
```

## 7. 输入输出流：`cin`、`cout`、`istream`、`ostream`

C 里常用：

```c
printf("hello\n");
scanf("%d", &x);
```

C++ 里常用：

```cpp
cout << "hello" << endl;
cin >> x;
```

### 7.1 `cout <<`

`cout` 是标准输出，通常就是终端。

```cpp
cout << "R1" << endl;
```

`<<` 在这里不是“左移运算”，而是一个流操作符，叫做**插入运算符**（stream insertion operator）。

它的意思是：

```text
把右边的东西插入到左边的输出流里
```

这一句等价于调用一个函数：

```cpp
operator<<(cout, "R1")
```

它的返回值是 `ostream&`，也就是返回同一个 `cout` 流对象的引用。

这就是为什么可以连续链式输出：

```cpp
cout << "name=" << e.name << " value=" << e.value << endl;
```

它相当于：

```cpp
operator<<(operator<<(operator<<(cout, "name="), e.name), " value=") << e.value << endl;
```

`endl` 表示换行并刷新输出缓冲。

### 7.2 `cin >>`

`cin` 是标准输入，通常就是键盘。

```cpp
int x;
cin >> x;
```

`>>` 在这里不是“右移运算”，而是一个流操作符，叫做**提取运算符**（stream extraction operator）。

它的意思是：

```text
从左边的输入流里提取一个内容，放进右边的变量
```

这一句等价于调用一个函数：

```cpp
operator>>(cin, x)
```

它的返回值是 `istream&`，也就是返回同一个输入流对象的引用。

这使得你可以连续读取：

```cpp
ss >> e.nodes[0] >> e.nodes[1] >> valStr;
```

### 7.3 `token` 的含义

这里的 `token` 不是特殊符号，它就是“一个按空白分隔出来的词”或“一个数据块”。

例如：

```text
R1   in   out  1k
```

会被分成四个 token：

- `R1`
- `in`
- `out`
- `1k`

`>>` 会跳过所有连续空白（空格、Tab、换行），然后从第一个非空白字符开始读，直到遇到下一个空白为止。

所以：

```text
R1    in\tout\n1k
```

也能读成相同的四个 token。

### 7.4 `istream& input`

`istream` 是“输入流”类型。`cin` 是一种 `istream`。

所以函数写成：

```cpp
void parseNetlist(istream& input, list<Element>& circuit)
```

好处是：这个 parser 不只可以从键盘读，也可以从文件读。

从键盘读：

```cpp
parseNetlist(cin, circuit);
```

从文件读：

```cpp
ifstream file("test.sp");
parseNetlist(file, circuit);
```

从内存字符串读：

```cpp
istringstream iss("R1 in out 1k\n");
parseNetlist(iss, circuit);
```

只要是输入流，都能传进去。

## 8. `stringstream`：把一行字符串当成输入流

parser 里有：

```cpp
stringstream ss(line);
```

意思是：

```text
把 line 这整行文字包装成一个输入流 ss
```

这样你可以把字符串当成文件一样读取。

例如：

```cpp
string line = "R1 in out 1k";
stringstream ss(line);

string name, n1, n2, value;
ss >> name >> n1 >> n2 >> value;
```

读完后：

```text
name  = "R1"
n1    = "in"
n2    = "out"
value = "1k"
```

`stringstream` 的好处：

- 它把一行字符串当成可读的流
- `>>` 的行为和 `cin` 一样，自动跳过空白
- 适合把每行网表拆成多个 token
- 方便测试，不需要真实文件

### 8.1 `stringstream` 和 `istringstream`

`stringstream` 可以读也可以写；
`istringstream` 只读。

对于 parser，通常更常用 `stringstream` 或 `istringstream` 来解析一行文本。

## 9. `if (ss >> name)` 是什么意思

代码里有：

```cpp
if (!(ss >> name)) continue;
```

`ss >> name` 不只是“读取”，它还会返回这个流本身。

`operator>>(ss, name)` 的返回值是 `istream&`，也就是返回 `ss` 这个流对象的引用。

而 `istream` 可以转换成 bool，用来表示流是否处于良好状态。

所以：

```cpp
if (ss >> name) {
    // 成功读到一个 token
}
```

如果这一行是空行，或读不到 `name`，`ss` 会变成失败状态，条件就是 false。

这是 C++ 流常见而优雅的写法。

## 10. C++ 的 `struct` 小差异

C 里：

```c
struct Element e;
```

C++ 里可以直接：

```cpp
Element e;
```

不用每次写 `struct Element`。

C++ 的 `struct` 里还可以给成员默认值：

```cpp
struct Element {
    string name;
    char type = '\0';
    double value = 0.0;
};
```

创建时：

```cpp
Element e;
```

`e.type` 自动是 `'\0'`，`e.value` 自动是 `0.0`。

## 11. 范围 for：遍历容器

C 风格遍历数组：

```c
for (int i = 0; i < n; i++) {
    printf("%d\n", a[i]);
}
```

C++ 遍历容器：

```cpp
for (const Element& e : circuit) {
    cout << e.name << endl;
}
```

读法是：

```text
对 circuit 里的每个 Element，把它临时叫做 e
```

如果要修改元素，就去掉 `const`：

```cpp
for (Element& e : circuit) {
    e.value = 0.0;
}
```

如果只读，推荐：

```cpp
for (const Element& e : circuit)
```

## 12. `auto`：让编译器推断类型

```cpp
for (const auto& e : circuit)
```

这里 `auto` 会被编译器推断为 `Element`。

所以这句等价于：

```cpp
for (const Element& e : circuit)
```

`auto` 只负责推断“基础类型”，引用和 const 仍然要你自己决定。

例如：

```cpp
auto e = someElement;
```

意思是：

```text
复制一份 someElement
e 是副本
```

如果 `Element` 很大，这会有复制成本。

```cpp
auto& e = someElement;
```

意思是：

```text
e 是 someElement 的可修改引用
改 e 就是在改 someElement
```

```cpp
const auto& e = someElement;
```

意思是：

```text
e 是 someElement 的只读引用
不复制
也不能修改
```

所以遍历容器时常见：

```cpp
for (const auto& e : circuit)
```

它适合只读遍历，因为：

```text
不复制每个 Element
也防止循环里误改 Element
```

学习阶段可以少用一点 `auto`，因为明确写类型更容易理解。等你看熟了，再用 `auto` 减少重复类型名。

## 13. 容器 container：标准库帮你写好的数据结构

“容器”这个词听起来抽象，其实意思很朴素：

```text
容器 = 用来装一堆元素的数据结构
```

C 里你自己写：

```c
int a[100];          // 数组
struct Node *head;   // 链表
```

C++ 标准库已经帮你写好了很多常用数据结构：

```cpp
vector<T>  // 动态数组
list<T>    // 链表
map<K,V>   // 有序键值表
unordered_map<K,V> // 哈希表
```

这里的 `T`、`K`、`V` 是类型参数。

比如：

```cpp
vector<string> nodes;
list<Element> circuit;
map<string, int> nodeId;
```

读法是：

```text
nodes  是一个装 string 的 vector
circuit 是一个装 Element 的 list
nodeId 是一个从 string 映射到 int 的 map
```

### 13.1 `vector<T>`：动态数组

`vector` 本质是连续内存里的数组，只是它能自动扩容。

```cpp
vector<string> nodes;
nodes.push_back("in");
nodes.push_back("out");
```

内存概念上像：

```text
nodes[0] nodes[1] nodes[2] ...
```

优点：

```text
支持 nodes[i] 快速访问
遍历很快
末尾 push_back 通常很快
内存连续，缓存友好
```

缺点：

```text
在中间插入/删除元素可能慢
因为后面的元素要整体移动
```

适合：

```text
一个元件的节点列表
矩阵 RHS 向量
解向量 x
存一组数值
```

### 13.2 `list<T>`：标准库链表

`list` 是链表。每个元素是一个节点，节点之间用指针连接。

```cpp
list<Element> circuit;
circuit.push_back(e);
```

概念上像：

```text
[Element] <-> [Element] <-> [Element]
```

优点：

```text
已知位置后插入/删除快
不会因为扩容导致整个数组搬家
```

缺点：

```text
不支持 circuit[i] 这种快速随机访问
只能一个个遍历
每个节点有额外指针开销
缓存不如 vector
```

适合：

```text
你明确想表达“链表”
经常在中间插入/删除
想按顺序遍历，不需要下标访问
```

对我们的第一版 parser，`list<Element>` 是可以的，因为我们就是按网表顺序存元件，然后顺序遍历 stamp。

### 13.3 `map<K,V>`：从 key 找 value

`map` 是“键值表”。

```cpp
map<string, int> nodeId;
nodeId["in"] = 1;
nodeId["out"] = 2;
```

读法：

```text
nodeId 是一个表：
string 节点名 -> int 节点编号
```

例如：

```cpp
int id = nodeId["in"];
```

就能取出 `"in"` 对应的编号。

这对 MNA 很重要。因为网表节点可能是：

```spice
R1 in out 1k
V1 vdd 0 5
```

但矩阵下标需要整数：

```text
in  -> 1
out -> 2
vdd -> 3
0   -> ground
```

所以后面会需要：

```cpp
map<string, int> nodeId;
```

或者：

```cpp
unordered_map<string, int> nodeId;
```

### 13.4 容器和元素类型

容器只负责“装东西”，装什么由尖括号里的类型决定：

```cpp
vector<int>           // 装 int
vector<double>        // 装 double
vector<string>        // 装 string
list<Element>         // 装 Element
map<string, int>      // string -> int
```

这一点有点像 C 里你写不同数组：

```c
int a[10];
double b[10];
```

只是 C++ 把“数组/链表/表”本身也做成了可复用模板。

### 13.5 容器常用操作

`vector` 和 `list` 都常用：

```cpp
c.push_back(x); // 往末尾加一个元素
c.size();       // 元素个数
c.empty();      // 是否为空
```

`vector` 额外常用：

```cpp
v[i];                   // 按下标访问
v.assign(first, last);  // 用迭代器范围 [first, last) 整体替换内容
```

`assign` 不是“在末尾追加”，而是先丢弃 `v` 原来的元素，再复制指定范围：

```cpp
vector<int> source{3, 5, 8};
vector<int> target{1, 2};

target.assign(source.begin(), source.end());
// target 现在是 {3, 5, 8}；source 不变
```

它大致等价于：

```cpp
target.clear();
for (int value : source) {
    target.push_back(value);
}
```

但 `assign` 直接表达“整体替换”。SparseLU 用它把 MNA 的 `colPtr/rowIndex` 复制成
solver 自己持有的固定 CSC pattern：

```cpp
impl_->colPtr.assign(matrix.colPtr.begin(), matrix.colPtr.end());
```

遍历容器：

```cpp
for (const auto& x : c) {
    // 只读访问 x
}
```

如果要修改：

```cpp
for (auto& x : c) {
    // 可以修改 x
}
```

### 13.6 我们项目里先这样选

```text
Element 链表:
    list<Element>

一个元件的节点:
    vector<string>

节点名到矩阵编号:
    map<string, int> 或 unordered_map<string, int>

RHS 和解向量:
    vector<double>

单链表稀疏矩阵:
    我们自己写 MatrixEntry* next
```

一句话记：

```text
容器就是标准库提供的数据结构。
vector 是动态数组，list 是链表，map 是查表。
```



## 14. `#include <iosfwd>`：只做前向声明

`parse.h` 里有：

```cpp
#include <iosfwd>
```

它提供 `std::istream` 这类流类型的前向声明。

因为 `parse.h` 只需要声明：

```cpp
void parseNetlist(std::istream& input, std::list<Element>& circuit);
```

这里没有真正使用 `istream` 的内部细节，只需要让编译器知道有这个类型存在。

所以用 `<iosfwd>` 比 `<iostream>` 更轻。

在 `.cpp` 里真正读写流时，再包含：

```cpp
#include <iostream>
#include <fstream>
```

## 15. C++ 里的 `struct`：比 C 的 struct 多了函数

C 里的 `struct` 主要是“把数据成员打包”：

```c
struct Point {
    int x;
    int y;
};
```

C++ 里的 `struct` 仍然可以这样用，但它还可以把“和这些数据密切相关的函数”也放进去：

```cpp
struct Point {
    int x = 0;
    int y = 0;

    void move(int dx, int dy) {
        x += dx;
        y += dy;
    }
};
```

这里：

```cpp
int x = 0;
int y = 0;
```

是成员变量，也就是对象里保存的数据。

```cpp
void move(int dx, int dy)
```

是成员函数，也就是属于这个 `struct` 的函数。

使用时：

```cpp
Point p;
p.move(1, 2);
```

可以理解成：

```text
让 p 这个 Point 对象执行 move
```

执行后：

```text
p.x = 1
p.y = 2
```

## 16. 对象、成员、`.` 和 `->`

创建一个结构体变量，在 C++ 里通常叫创建一个对象：

```cpp
Point p;
```

这里 `p` 是一个 `Point` 对象。

访问对象里的成员，用点号：

```cpp
p.x = 10;
p.y = 20;
p.move(1, 2);
```

如果你手里是指针：

```cpp
Point* ptr = &p;
```

访问指针指向的对象成员，用箭头：

```cpp
ptr->x = 10;
ptr->move(1, 2);
```

箭头其实是下面写法的简写：

```cpp
(*ptr).x = 10;
(*ptr).move(1, 2);
```

所以先记：

```text
对象本体用 .
对象指针用 ->
```

在我们的矩阵链表里：

```cpp
MatrixEntry* cur = head;
cur->col
cur->next
```

因为 `cur` 是指针，所以用 `->`。

## 17. 成员函数里的 `this`

成员函数执行时，C++ 会偷偷传进来一个指针，叫：

```cpp
this
```

`this` 指向“正在调用这个成员函数的对象”。

例如：

```cpp
struct Box {
    int value = 0;

    void set(int x) {
        value = x;
    }
};
```

使用：

```cpp
Box b;
b.set(10);
```

执行 `b.set(10)` 时，`this` 指向 `b`。

所以：

```cpp
value = x;
```

可以理解成：

```cpp
this->value = x;
```

如果参数名和成员名一样，`this` 就特别有用：

```cpp
struct Box {
    int value = 0;

    void set(int value) {
        this->value = value;
    }
};
```

这里：

```cpp
this->value
```

表示当前对象的成员变量。

右边的：

```cpp
value
```

表示函数参数。

一句话：

```text
this 是当前对象的指针
*this 是当前对象本体
this->member 是当前对象的成员
```

## 18. 构造函数：创建对象时自动执行的成员函数

构造函数是一种特殊成员函数。

特点：

```text
1. 名字必须和 struct/class 名字一样
2. 没有返回类型，连 void 都不写
3. 创建对象时自动调用
```

例如：

```cpp
struct Box {
    int value;

    Box(int x) {
        value = x;
    }
};
```

使用：

```cpp
Box b(10);
```

会自动调用：

```cpp
Box(int x)
```

并让：

```text
x = 10
value = 10
```

### 18.1 默认构造函数

不带参数的构造函数叫默认构造函数：

```cpp
struct Box {
    int value;

    Box() {
        value = 0;
    }
};
```

它对应：

```cpp
Box b;
```

如果你完全不写构造函数，C++ 可能会自动生成一个简单的默认构造函数。

但如果你写了带参数构造函数：

```cpp
Box(int x) {
    value = x;
}
```

那：

```cpp
Box b;
```

可能就不能用了，除非你自己再写一个 `Box()`。

### 18.2 构造函数可以重载

C++ 允许同名函数，只要参数不同。

这叫函数重载。

构造函数也可以重载：

```cpp
struct Box {
    int value;

    Box() {
        value = 0;
    }

    Box(int x) {
        value = x;
    }
};
```

调用时：

```cpp
Box a;      // 调用 Box()
Box b(10);  // 调用 Box(int x)
```

编译器根据你传了什么参数，选择对应构造函数。

### 18.3 成员初始化列表

`mna.cpp` 里有：

```cpp
struct SparseMatrix {
    int n = 0;
    vector<MatrixEntry*> rowHead;

    explicit SparseMatrix(int size) : n(size), rowHead(size, nullptr) {}
};
```

这一句：

```cpp
explicit SparseMatrix(int size) : n(size), rowHead(size, nullptr) {}
```

是构造函数。

拆开：

```text
explicit
    禁止隐式转换，先理解成安全标记

SparseMatrix
    构造函数名，和 struct 名一样

(int size)
    参数，创建时传入矩阵大小

:
    后面开始写成员初始化列表

n(size)
    把成员变量 n 初始化成参数 size

rowHead(size, nullptr)
    把成员变量 rowHead 初始化成 size 个 nullptr

{}
    函数体，这里为空，因为初始化已经做完了
```

先把它翻译成更像 C 的写法：

```cpp
SparseMatrix(int size) {
    n = size;
    rowHead = vector<MatrixEntry*>(size, nullptr);
}
```

但 C++ 更推荐初始化列表，因为它是“创建成员时直接初始化”。

### 18.4 `vector(size, value)` 到底是什么意思

`vector` 有一种创建方式：

```cpp
vector<类型> 名字(数量, 初始值);
```

例如：

```cpp
vector<int> a(5, 0);
```

表示：

```text
创建 5 个 int，每个都是 0
```

结果：

```text
a = [0, 0, 0, 0, 0]
```

再比如：

```cpp
vector<double> b(3, 1.5);
```

表示：

```text
b = [1.5, 1.5, 1.5]
```

我们的：

```cpp
vector<MatrixEntry*> rowHead;
```

表示：

```text
rowHead 是一个动态数组
数组里的每个元素都是 MatrixEntry* 指针
```

所以：

```cpp
rowHead(size, nullptr)
```

表示：

```text
创建 size 个 MatrixEntry* 指针
每个指针都是 nullptr
```

如果：

```text
size = 4
```

那么：

```text
rowHead[0] = nullptr
rowHead[1] = nullptr
rowHead[2] = nullptr
rowHead[3] = nullptr
```

画成矩阵行头：

```text
rowHead
+-----------+-----------+-----------+-----------+
| nullptr   | nullptr   | nullptr   | nullptr   |
+-----------+-----------+-----------+-----------+
   第0行       第1行       第2行       第3行
```

每个 `nullptr` 表示这一行链表现在是空的。

## 19. 指针、`nullptr`、`new` 和 `delete`

### 19.1 `nullptr` 是空指针

C 里常用：

```c
NULL
```

C++ 里推荐：

```cpp
nullptr
```

例如：

```cpp
MatrixEntry* p = nullptr;
```

意思是：

```text
p 是一个 MatrixEntry 指针
但它现在不指向任何 MatrixEntry
```

链表头为 `nullptr` 时，表示链表为空：

```cpp
if (head == nullptr) {
    // 这一行没有非零元
}
```

### 19.2 `new` 创建对象

在 C 里，动态申请内存常用：

```c
Node* p = malloc(sizeof(Node));
```

C++ 里可以写：

```cpp
MatrixEntry* entry = new MatrixEntry;
```

意思是：

```text
在堆上创建一个 MatrixEntry 对象
返回它的地址
把地址放进 entry 指针里
```

之后通过指针设置成员：

```cpp
entry->row = row;
entry->col = col;
entry->value = value;
entry->next = nullptr;
```

### 19.3 `delete` 释放对象

如果你用：

```cpp
new MatrixEntry
```

创建了对象，用完后就要：

```cpp
delete entry;
```

`delete` 的意思是：

```text
释放 entry 指向的那个对象占用的内存
```

类比 C：

```c
Node* p = malloc(sizeof(Node));
free(p);
```

C++：

```cpp
MatrixEntry* p = new MatrixEntry;
delete p;
```

如果只 `new` 不 `delete`，程序会内存泄漏。

## 20. 析构函数：对象销毁时自动执行

析构函数也是一种特殊成员函数。

特点：

```text
1. 名字是 ~类型名
2. 没有返回类型
3. 没有参数
4. 对象销毁时自动调用
```

`mna.cpp` 里：

```cpp
~SparseMatrix() {
    clear();
}
```

意思是：

```text
SparseMatrix 对象销毁时，自动调用 clear()
```

例如：

```cpp
{
    SparseMatrix A(12);
    // 使用 A
} // 离开这个作用域，A 自动调用 ~SparseMatrix()
```

为什么需要析构？

因为 `SparseMatrix` 里有很多 `new MatrixEntry` 创建出来的链表节点。

对象不用时，必须把它们全部 `delete` 掉。

### 20.1 `clear()` 怎么释放链表

`SparseMatrix` 里：

```cpp
void clear() {
    for (MatrixEntry*& head : rowHead) {
        while (head != nullptr) {
            MatrixEntry* old = head;
            head = head->next;
            delete old;
        }
    }
}
```

先看：

```cpp
for (MatrixEntry*& head : rowHead)
```

`rowHead` 的每个元素类型是：

```cpp
MatrixEntry*
```

也就是一个指针。

`MatrixEntry*& head` 表示：

```text
head 是 rowHead 里某个指针本体的引用
```

为什么要引用？

因为我们要在清理时真的修改：

```cpp
rowHead[i]
```

让它最后变成：

```cpp
nullptr
```

如果写成：

```cpp
MatrixEntry* head
```

那 `head` 只是 `rowHead[i]` 的一份拷贝。你改 `head`，`rowHead[i]` 本身不变。

再看链表删除过程。假设某一行是：

```text
head -> A -> B -> C -> nullptr
```

第一次循环：

```cpp
MatrixEntry* old = head;
```

保存当前第一个节点：

```text
old  -> A
head -> A -> B -> C -> nullptr
```

然后：

```cpp
head = head->next;
```

让行头前进到下一个节点：

```text
old  -> A
head -> B -> C -> nullptr
```

然后：

```cpp
delete old;
```

释放 A。

下一轮释放 B，再下一轮释放 C。

最后：

```text
head == nullptr
```

这一行链表清空。

注意不能先 `delete head` 再取 `head->next`：

```cpp
delete head;
head = head->next; // 错，head 指向的对象已经被释放
```

所以必须先保存旧节点、移动 head，再 delete 旧节点。

## 21. C++ 自动生成的特殊成员函数

C++ 有几类和对象生命周期有关的“特殊成员函数”。

它们特殊在于：

```text
你不写时，编译器有时会自动帮你生成
你写了以后，就可以控制对象怎么创建、复制、移动、销毁
```

先用一个简单类型举例：

```cpp
struct Box {
    int value = 0;
};
```

哪怕你只写了一个 `value`，C++ 也可能让下面这些操作成立：

```cpp
Box a;          // 默认构造
Box b = a;      // 复制构造
Box c(a);       // 复制构造
Box d;
d = a;          // 复制赋值
```

因为编译器会默认生成一些函数。

### 21.1 六类常见特殊成员函数总表

对一个类型：

```cpp
struct T { ... };
```

常见特殊成员函数包括：

```cpp
T();
```

默认构造函数。对应：

```cpp
T a;
```

意思是“不借助别的同类对象，也不传参数，创建一个对象”。

---

```cpp
T(const T& other);
```

复制构造函数。对应：

```cpp
T b = a;
T c(a);
```

意思是“借用另一个已有对象 `a`，创建一个新对象 `b/c`”。

这里的 `other` 是已有对象的只读引用。

---

```cpp
T& operator=(const T& other);
```

复制赋值函数。对应：

```cpp
T a;
T b;
b = a;
```

意思是“`b` 已经存在了，现在把 `a` 的内容赋给 `b`”。

---

```cpp
T(T&& other);
```

移动构造函数。对应一些“从临时对象创建新对象”的场景：

```cpp
T makeT();
T a = makeT();
```

这个以后再深入。现在先知道：`&&` 是右值引用，常用于“搬走资源”，不是普通引用 `&`。

---

```cpp
T& operator=(T&& other);
```

移动赋值函数。对应一些“把临时对象搬进已有对象”的场景：

```cpp
T a;
a = makeT();
```

这个也以后再深入。

---

```cpp
~T();
```

析构函数。对应：

```text
对象生命周期结束
```

例如离开作用域时自动调用，用来释放资源。

### 21.1.1 `= default`：要求编译器生成默认实现

如果某个特殊成员函数的默认行为正好符合需求，可以写：

```cpp
T(T&&) noexcept = default;
T& operator=(T&&) noexcept = default;
~T() = default;
```

这不是“函数什么也不做”。它的意思是：

```text
请编译器按照每个成员自己的规则，自动生成这个函数的实现。
```

例如：

```cpp
class Solver {
    unique_ptr<Impl> impl_;
public:
    Solver(Solver&&) noexcept = default;
    Solver& operator=(Solver&&) noexcept = default;
};
```

因为 `unique_ptr` 自己“不可复制、可移动”，编译器生成的移动赋值大致相当于：

```cpp
Solver& operator=(Solver&& other) noexcept {
    impl_ = std::move(other.impl_);
    return *this;
}
```

实际实现会处理自赋值等细节，但核心就是把 `impl_` 的唯一所有权交给目标对象。

`SparseLuFactorization` 的析构、移动构造和移动赋值都使用 `= default`。它们写在
`.cpp`，是因为那里已经看到了完整的 `Impl` 定义。

### 21.2 现在 `SparseMatrix` 写了哪些

`SparseMatrix` 里有：

```cpp
SparseMatrix(const SparseMatrix&) = delete;
SparseMatrix& operator=(const SparseMatrix&) = delete;
```

还有：

```cpp
explicit SparseMatrix(int size) : n(size), rowHead(size, nullptr) {}

~SparseMatrix() {
    clear();
}
```

所以它的意思是：

```text
允许：
    SparseMatrix A(10);

禁止：
    SparseMatrix B = A;
    SparseMatrix C(A);
    B = A;

销毁时：
    自动 clear()
```

注意：

```cpp
explicit SparseMatrix(int size)
```

不是编译器默认生成的特殊成员函数。它是我们自己写的“带 int 参数的构造函数”。

### 21.3 默认构造函数 `T()`

默认构造函数没有参数：

```cpp
T();
```

例如：

```cpp
struct Box {
    int value = 0;
};
```

通常可以：

```cpp
Box b;
```

这会默认创建一个 `Box`。

但如果你写了自己的带参数构造函数：

```cpp
struct Box {
    int value;

    Box(int x) {
        value = x;
    }
};
```

那么：

```cpp
Box b;      // 可能不允许
Box c(10);  // 允许
```

如果你还想允许无参创建，需要自己写：

```cpp
Box() {
    value = 0;
}
```

在我们的 `SparseMatrix` 里，我们没有写：

```cpp
SparseMatrix();
```

所以我们不打算允许：

```cpp
SparseMatrix A;
```

我们希望必须明确给大小：

```cpp
SparseMatrix A(12);
```

### 21.4 复制构造函数 `T(const T& other)`

这句：

```cpp
SparseMatrix(const SparseMatrix& other)
```

叫复制构造函数。

它对应：

```cpp
SparseMatrix A(10);
SparseMatrix B = A;
```

或者：

```cpp
SparseMatrix B(A);
```

意思是：

```text
用已有的 A 创建新的 B
```

参数：

```cpp
const SparseMatrix& other
```

表示：

```text
把已有的 SparseMatrix 作为只读引用传进来
```

为什么是引用？

因为如果写成：

```cpp
SparseMatrix(SparseMatrix other)
```

为了把 `other` 传进来，又要复制一次 `SparseMatrix`，这会无限递归。

所以复制构造函数的标准参数形式是：

```cpp
const 类型名& other
```

我们的代码写成：

```cpp
SparseMatrix(const SparseMatrix&) = delete;
```

只是省略了参数名 `other`，完整写法是：

```cpp
SparseMatrix(const SparseMatrix& other) = delete;
```

因为这个函数被禁止使用，参数名字没有用，所以可以省略。

### 21.5 复制赋值函数 `operator=`

复制赋值函数长这样：

```cpp
T& operator=(const T& other);
```

它对应：

```cpp
T a;
T b;
b = a;
```

注意它和复制构造不同。

复制构造是：

```cpp
T b = a;
```

这时 `b` 原来不存在，是正在创建。

复制赋值是：

```cpp
b = a;
```

这时 `b` 已经存在，只是把 `a` 赋给它。

### 21.6 `= delete` 是禁止使用这个函数

`= delete` 是 C++ 的特殊语法。

它不是普通赋值。

它的意思是：

```text
这个函数被删除了，不允许调用
```

所以：

```cpp
SparseMatrix(const SparseMatrix&) = delete;
```

表示：

```text
禁止 SparseMatrix B = A
禁止 SparseMatrix B(A)
```

为什么要禁止？

因为 `SparseMatrix` 里面有：

```cpp
vector<MatrixEntry*> rowHead;
```

默认复制只会复制指针地址，不会复制整条链表。

会变成：

```text
A.rowHead[0] -> 节点1 -> 节点2
B.rowHead[0] -> 节点1 -> 节点2
```

两个矩阵指向同一批节点。

最后 A 析构时 delete 这些节点，B 析构时又 delete 一遍，程序就坏了。

### 21.7 `operator=` 是赋值运算符函数名

这句：

```cpp
SparseMatrix& operator=(const SparseMatrix&) = delete;
```

不是声明一个叫 `operator` 的变量。

拆开：

```text
SparseMatrix&
    返回类型

operator=
    函数名，表示赋值运算符 =

(const SparseMatrix&)
    参数，表示右边那个 SparseMatrix

= delete
    禁止使用这个函数
```

C++ 允许把运算符写成函数。

这种语法叫运算符重载。

`operator=` 是一个完整函数名，意思是“赋值号函数”。

当你写：

```cpp
B = A;
```

C++ 会理解成：

```cpp
B.operator=(A);
```

也就是调用 `B` 的 `operator=` 成员函数。

如果真的要定义赋值，可以像这样：

```cpp
struct Box {
    int value = 0;

    Box& operator=(const Box& other) {
        value = other.value;
        return *this;
    }
};
```

这里：

```cpp
return *this;
```

返回当前对象本体。

赋值运算符通常返回左边对象的引用，是为了支持：

```cpp
c = b = a;
```

但我们的 `SparseMatrix` 不允许复制，所以写：

```cpp
SparseMatrix& operator=(const SparseMatrix&) = delete;
```

表示：

```text
禁止 B = A
```

### 21.8 两句禁止分别管什么

```cpp
SparseMatrix(const SparseMatrix&) = delete;
```

禁止创建时复制：

```cpp
SparseMatrix A(10);
SparseMatrix B = A; // 禁止
SparseMatrix C(A);  // 禁止
```

```cpp
SparseMatrix& operator=(const SparseMatrix&) = delete;
```

禁止已有对象之间赋值：

```cpp
SparseMatrix A(10);
SparseMatrix B(20);
B = A;              // 禁止
```

### 21.9 为什么 `SparseMatrix&` 要有 `&`

在：

```cpp
SparseMatrix& operator=(const SparseMatrix& other)
```

第一个 `SparseMatrix&` 是返回类型。

表示如果赋值成功，返回左边对象本体的引用。

例如：

```cpp
B = A
```

赋值函数通常返回 `B`。

所以返回类型写：

```cpp
SparseMatrix&
```

但我们这里 `= delete`，不会真的返回任何东西。

这个返回类型只是因为 `operator=` 的标准格式一般长这样。

## 22. 运算符重载：完整加法例子

C++ 可以把运算符写成函数。

例如定义加法：

```cpp
struct Vec2 {
    double x = 0.0;
    double y = 0.0;

    Vec2 operator+(const Vec2& other) const {
        Vec2 result;
        result.x = x + other.x;
        result.y = y + other.y;
        return result;
    }
};
```

使用：

```cpp
Vec2 a;
a.x = 1;
a.y = 2;

Vec2 b;
b.x = 3;
b.y = 4;

Vec2 c = a + b;
```

这一句：

```cpp
Vec2 c = a + b;
```

可以理解成：

```cpp
Vec2 c = a.operator+(b);
```

所以：

```cpp
operator+
```

是函数名，表示加号。

末尾这个 `const`：

```cpp
Vec2 operator+(const Vec2& other) const
```

表示这个成员函数不会修改左边的 `a`。

加法通常返回新对象：

```cpp
Vec2
```

赋值通常返回左边对象引用：

```cpp
Vec2&
```

先记：

```text
operator+ 通常不改自己，返回新结果
operator= 通常改自己，返回自己引用
```

## 23. `map` 常用操作

`map<K, V>` 是一个键值表，给定 key 查找 value。

```cpp
map<string, int> nodeId;
```

一项大概是：

```text
{ key: "IN", value: 0 }
```

### 23.1 增、查、改

```cpp
map<string, int> m;

// 插入/更新
m["IN"] = 1;          // 若 "IN" 不存在则插入，否则覆盖
m["OUT"] = 2;

// 读取
int id = m["IN"];     // 取 "IN" 的值，但如果不存在会插入默认值 0！

// 安全查找（推荐）
auto it = m.find("IN");
if (it != m.end()) {      // 找到了
    int id = it->second;  // 取值
} else {                  // 没找到
    ...
}
```

用 `[]` 读取时如果 key 不存在，`map` 会**悄悄插入一个默认值**。所以不确定 key 在不在时用 `find` 更安全。

### 23.2 迭代器与 pair

`find` 返回一个迭代器，**不是值本身**：

```cpp
auto it = m.find("IN");
//      ↑ 类型是 map<string,int>::iterator
//      指向一个 pair<const string, int>
//      即 { key: "IN", value: 1 }
```

迭代器像指针一样，通过 `it->first` 和 `it->second` 访问键值：

```cpp
it->first   // "IN"      — 键
it->second  // 1         — 值
```

如果没找到，`find` 返回 `m.end()`——一个特殊的"尾后"迭代器，不指向任何元素。

### 23.3 其他常用操作

```cpp
m.size();         // 键值对个数
m.empty();        // 是否为空
m.clear();        // 清空
m.erase("IN");    // 删除 key="IN" 的项
m.erase(it);      // 删除迭代器指向的项

// 遍历
for (const auto& pair : m) {
    pair.first;   // key
    pair.second;  // value
}
```

### 23.4 为什么 `it->second` 要复制

项目里常见：

```cpp
device::DiodeModelParams params = it->second;  // 复制一份
applyDiodeInstanceParams(params, diode);       // 修改副本
```

`it->second` 是 map 里存的那个对象。如果不复制直接拿引用修改，同一个模型的所有实例都会受影响。复制保证了「模型默认值是模板，每个实例有自己的参数」。

### 23.5 速查表

```text
m[k] = v     → 插入或更新 key k 的值为 v
m[k]         → 取值（不存在会插入默认值，慎用）
m.find(k)    → 安全查找，返回迭代器，找不到返回 m.end()
m.size()     → 键值对个数
m.empty()    → 是否为空
m.clear()    → 清空
m.erase(k)   → 删除 key 为 k 的项
it->first    → 迭代器指向的 key
it->second   → 迭代器指向的 value
```

## 24. 异常：`throw runtime_error`

`mna.cpp` 里有：

```cpp
throw runtime_error("未找到节点编号: " + nodeName);
```

这表示遇到无法继续的错误时，抛出一个异常。

外层用：

```cpp
try {
    // 可能抛异常的代码
} catch (const exception& ex) {
    cerr << "生成 MNA 失败: " << ex.what() << endl;
}
```

如果 `try` 里面抛出了异常，程序会跳到对应的 `catch`。

`ex.what()` 会返回错误信息。

这和 C 里不断返回错误码不同。C++ 可以在深层函数里直接 `throw`，外层统一处理。

学习阶段先记：

```text
throw runtime_error(...) 表示报错并中断当前流程。
try/catch 用来接住错误并打印。
```

### 24.1 `assert`：开发时检查不变量

`assert` 定义在 `<cassert>` 中：

```cpp
#include <cassert>

assert(matrix.rows == matrix.cols);
```

它表达的不是“用户输入可能错”，而是：

```text
程序执行到这里时，这个条件必须为真；
若为假，说明前面的内部逻辑已经违反了自己的约定。
```

条件为真时，`assert` 不做任何事；条件为假时，程序会立刻终止，并打印断言所在的
文件、行号和条件。

```cpp
assert(impl_->symbolic != nullptr);
```

在 SparseLU 中，这表示调用 `factorize` 前必须已经完成 `analyze`。它用于让开发阶段的
错误尽早暴露，而不是给正常运行路径提供可恢复的报错。

如果编译时定义了 `NDEBUG`，标准库通常会完全移除 `assert`。因此不要把有副作用的代码
写进断言：

```cpp
assert(i++ < n); // 不好：Release 下 i 根本不会递增
```

`assert` 和 `throw runtime_error` 的分工可以先这样记：

```text
assert               → 内部不变量被破坏，主要给开发者发现 bug
throw runtime_error  → 正常运行中确实可能发生的失败，交给上层处理
```

## 25. 输出格式：`setw` 和 `setprecision`

`mna.cpp` 打印矩阵时用了：

```cpp
cout << setw(12) << name;
cout << setprecision(6) << value;
```

这些来自：

```cpp
#include <iomanip>
```

`setw(12)` 表示下一个输出项占 12 个字符宽度。

例如：

```cpp
cout << setw(12) << "V(IN)";
```

会把列对齐，方便看矩阵。

`setprecision(6)` 表示数字输出精度为 6 位有效数字。

这些只影响打印格式，不影响矩阵里的真实数值。

## 26. `static_cast<int>(...)`：显式类型转换

`mna.cpp` 里有：

```cpp
int nextIndex = static_cast<int>(index.variableNames.size());
```

`vector.size()` 返回的是 `size_t`，这是无符号整数。

但我们的矩阵下标用 `int`。为了避免编译器警告，显式写：

```cpp
static_cast<int>(...)
```

可以读成：

```text
我明确知道这里要把 size_t 转成 int。
```

C 风格也可以写：

```cpp
(int)index.variableNames.size()
```

但 C++ 更推荐 `static_cast<int>`，因为它更明显、更可控。

## 27. `class`：和 `struct` 的真正差别

C++ 中 `class` 和 `struct` 都能有成员变量、成员函数、构造函数和析构函数。
语法能力几乎完全相同：

```cpp
struct Point {
    int x = 0;
    void move(int dx) { x += dx; }
};

class Point2 {
    int x = 0;
    void move(int dx) { x += dx; }
};
```

真正的默认差别只有一个：

```text
struct 的成员默认是 public
class  的成员默认是 private
```

所以工程里通常约定：

```text
struct → 主要表示一组公开的数据，例如 CscMatrix、器件参数、选项
class  → 主要表示一个有不变量、资源或操作流程的对象，例如 SparseLuFactorization
```

### 27.1 `public` / `private`：对象的接口与内部状态

```cpp
class Counter {
public:
    void add(int amount) {
        value_ += amount;
    }

    int value() const {
        return value_;
    }

private:
    int value_ = 0;
};
```

外部代码只能使用 `public` 的接口：

```cpp
Counter c;
c.add(3);          // 可以
int n = c.value(); // 可以

// c.value_ = -1;  // 不可以：private 成员只能由 Counter 自己访问
```

这样做的目的不是“故意麻烦”，而是让类自己维护规则。例如计数不允许为负时，
规则只写在 `add` 中；外部不能直接绕过它改成员。

成员名末尾加 `_` 是常见命名约定，表示“这是对象内部成员”，不是 C++ 强制语法。

### 27.2 `class` 对象的常见使用方式

```cpp
SparseLuFactorization lu;  // 创建对象
lu.analyze(A);             // 调用公开成员函数
lu.factorize(A);
vector<double> x = lu.solve(b);
```

把它和 `struct` 的数据对象对比：

```cpp
CscMatrix A;
A.rows = 10;              // 直接填写公开数据
```

前者强调“调用操作”；后者强调“保存数据”。这就是我们选择 `class` 或 `struct`
时最实用的判断方式。

## 28. `const` 成员函数：承诺不改对象

你已经见过参数的 `const T&`，表示函数不修改传进来的对象。`const` 还能写在
成员函数末尾：

```cpp
class Counter {
public:
    int value() const {
        return value_;
    }
private:
    int value_ = 0;
};
```

末尾的 `const` 表示：这个函数不修改当前对象，也就是不能改 `value_`。

```cpp
int value() const;  // 查询：只读
void add(int n);    // 操作：允许修改成员
```

这样可以让只读对象也安全地调用查询函数：

```cpp
const Counter c;
c.value();   // 可以
// c.add(1); // 不可以
```

常见命名规律：`size()`、`empty()`、`has_value()`、`dimension()` 这类查询一般
应写成 `const`；`push_back()`、`clear()`、`factorize()` 这类改变状态的函数不能写。

## 29. 枚举：`enum class`

当一个值只能是几个固定选项之一，不要用神秘整数：

```cpp
enum class IntegrationMethod {
    BackwardEuler,
    Trapezoidal
};

IntegrationMethod method = IntegrationMethod::BackwardEuler;
```

`enum class` 是现代 C++ 推荐形式。它有自己的作用域，成员必须写全名：

```cpp
IntegrationMethod::Trapezoidal
```

这能避免不同枚举中的同名成员相互冲突，也避免不小心把整数当作方法传入。

旧式写法：

```cpp
enum IntegrationMethod { BackwardEuler, Trapezoidal };
```

其中 `BackwardEuler` 会直接泄漏到外层作用域，类型检查也较弱；新代码优先用
`enum class`。

## 30. 初始化：成员默认值、花括号与 `explicit`

### 30.1 成员默认值

```cpp
struct SolverOptions {
    bool verbose = false;
    double tolerance = 1e-9;
};
```

创建时：

```cpp
SolverOptions options;
```

成员会得到上面的默认值。调用方只改自己关心的项目即可：

```cpp
options.verbose = true;
```

### 30.2 花括号初始化 `{}`

```cpp
SolverOptions a{};                    // 使用成员默认值
SolverOptions b{true, 1e-6};          // 按成员顺序初始化
vector<int> v{1, 2, 3};               // 三个元素
```

`{}` 常被称作统一初始化。对一个没有成员的对象，`T{}` 也常表示“构造一个默认
的 `T`”。因此默认参数：

```cpp
void run(SolverOptions options = {});
```

可以理解为：调用者不传 `options` 时，使用 `SolverOptions{}`。

注意花括号会阻止某些可能丢失精度的窄化转换：

```cpp
int a = 3.5;   // 能编译，但小数被丢掉
// int b{3.5}; // 通常报错，更安全
```

### 30.3 `explicit`：阻止意外的单参数转换

```cpp
class Matrix {
public:
    explicit Matrix(int n);
};
```

没有 `explicit` 时，C++ 可能把一个 `int` 悄悄变成 `Matrix`：

```cpp
void use(Matrix m);
use(10);  // 可能隐式调用 Matrix(10)，通常并非我们想要的
```

加上 `explicit` 后，调用者必须明确写：

```cpp
use(Matrix(10));
```

只要单参数构造函数表示的不是“自然的类型转换”，就建议加 `explicit`。

## 31. `std::optional<T>`：可能有值，也可能没有

`optional<T>` 表示“一个 `T`，但它也允许不存在”。例如 `.TRAN` 指令可以没有，
也可以只出现一次：

```cpp
optional<TransientAnalysisArguments> transient;
```

它比用魔法值（例如 `timeStep = -1`）表达“没有”更清楚。

```cpp
optional<int> result;

result = 42;         // 现在有值
result.reset();      // 现在没有值

if (result.has_value()) {
    int n = *result; // 取其中的值
}
```

也可写得更短：

```cpp
if (result) {
    cout << *result;
}
```

取值前必须先确认有值；直接对空 `optional` 解引用是错误的。若想提供后备值：

```cpp
int n = result.value_or(0);
```

## 32. 智能指针与所有权

裸指针 `T*` 只说明“这里有一个地址”，没有说明谁负责释放对象。现代 C++ 更希望
用类型把所有权写清楚。

### 32.1 `unique_ptr<T>`：唯一拥有

```cpp
unique_ptr<Matrix> p = make_unique<Matrix>(10);
```

`p` 独占这个 `Matrix`；`p` 离开作用域时对象自动销毁。

`make_unique<Matrix>(10)` 的意思是“在堆上创建一个 `Matrix(10)`，并立刻把唯一
所有权装进 `unique_ptr`”。它大致等价于：

```cpp
unique_ptr<Matrix> p(new Matrix(10));
```

但应优先写 `make_unique`：不需要手写 `new`，更短，也避免在复杂表达式里对象创建
成功、`unique_ptr` 尚未来得及接管时发生异常导致泄漏的问题。

```cpp
p->factorize();  // 像普通指针一样用 ->
```

不能复制：

```cpp
// auto q = p; // 错误：不能有两个唯一拥有者
```

但可以移动所有权：

```cpp
auto q = std::move(p);
// p 现在为空；q 成为唯一拥有者
```

### 32.2 从函数返回：所有权怎样转交

`unique_ptr` 特别适合“函数创建对象，调用者接管对象”的场景：

```cpp
unique_ptr<Matrix> makeMatrix(int n) {
    auto A = make_unique<Matrix>(n);
    return A;
}

auto B = makeMatrix(10);
```

`A` 和 `B` 的类型都是 `unique_ptr<Matrix>`。`return A` 不会复制底层的
`Matrix`，而是把唯一所有权从 `A` 移动给 `B`。整个生命周期是：

```text
A 创建并拥有那块 Matrix 内存
↓
return 时所有权转给 B
↓
A 销毁，但 A 已经为空
↓
那块 Matrix 内存仍在
↓
B 离开作用域 / 被销毁
↓
B 自动 delete 那块 Matrix 内存
```

因此函数结束时销毁的是“已经不再拥有对象的 `A`”，不是底层 `Matrix`。
底层对象会一直存活到当前拥有者 `B` 销毁为止。

### 32.3 `shared_ptr<T>`：共享拥有（谨慎使用）

```cpp
shared_ptr<Model> a = make_shared<Model>();
shared_ptr<Model> b = a;
```

`a` 和 `b` 共同拥有同一个对象；最后一个 `shared_ptr` 销毁时对象才释放。
它适合确实没有单一所有者的共享对象，但有引用计数开销，也可能形成循环引用。
大多数“对象明确属于某个类/容器”的情况，优先 `unique_ptr`。

### 32.4 三种指针先这样理解

```text
T*              → 只借用/观察地址；不表达所有权
unique_ptr<T>   → 唯一负责释放
shared_ptr<T>   → 多人共同负责释放
```

不要从同一个裸指针创建两个 `unique_ptr`，否则会 double free。

## 33. 移动语义、`std::move` 与 Rule of Zero

复制通常意味着“再做一份资源”：

```cpp
vector<double> b = a;  // 复制所有元素
```

移动意味着“把资源的控制权交出去”，避免复制大量数据：

```cpp
vector<double> b = std::move(a);
```

移动后 `b` 接管原来 `a` 的内存。`a` 仍是合法对象，但其内容是“有效但未指定”的，
不要假设它仍保存原来的元素；若要继续使用，先重新赋值或 `clear()`。

`std::move(a)` **本身不移动任何东西**；它只是把 `a` 标记成“可以移动”，实际是否
移动取决于被调用的构造函数/赋值函数。

### 33.1 `T&&`：右值引用到底表示什么

```cpp
T&        // 左值引用：引用一个仍由调用方正常使用的对象
const T&  // 只读引用：借用对象，不复制
T&&       // 右值引用：引用一个允许被转移资源的对象
```

`&&` 在这里是类型语法，不是逻辑与运算符。

```cpp
SparseLuFactorization a;
SparseLuFactorization b(std::move(a));
```

`a` 本来是一个有名字的普通对象；`std::move(a)` 把它转换成可匹配 `T&&` 参数的
右值。随后移动构造函数才有权把 `a.impl_` 的所有权转给 `b.impl_`：

```text
移动前：a.impl_ → Impl
移动后：a.impl_ = nullptr，b.impl_ → 原来的 Impl
```

所以 `std::move` 只是一次类型转换/许可，不执行搬运；真正搬运的是被选中的移动构造
或移动赋值函数。移动后的源对象仍合法，但不要继续假设它保存原来的资源。

### 33.2 `noexcept`：承诺移动不会抛异常

```cpp
T(T&& other) noexcept = default;
```

`noexcept` 表示这个函数承诺不会有异常逃出。若异常真的逃出，程序会调用
`std::terminate()`，而不是继续传播异常。

`unique_ptr` 的移动只转交一个指针的所有权，本身不抛异常，因此
`SparseLuFactorization` 的移动构造/移动赋值可以安全标为 `noexcept`。

这也会影响容器：`vector<T>` 扩容搬迁元素时，需要考虑异常安全。若 `T` 的移动是
`noexcept`，`vector` 通常可以直接移动元素；若移动可能抛异常且类型可复制，`vector`
常会优先复制以保留更强的异常安全保证。对于不可复制的资源拥有者，`noexcept` 尤其自然。

如果一个类拥有资源，通常有三条路线：

```text
只存 vector/string/unique_ptr 等 RAII 成员
    → 尽量不自己写析构、复制、移动：Rule of Zero

资源不能复制，但能转移
    → delete 复制，default 移动

直接管理裸资源（C 库句柄、new[] 等）
    → 必须认真定义/删除析构、复制、移动：Rule of Five
```

`SparseLuFactorization` 是第二种：KLU 分解不能随便复制，所以它删除复制操作，
保留移动操作。

## 34. RAII：把资源生命周期绑到对象生命周期

RAII 是 C++ 很核心的习惯：

```text
Resource Acquisition Is Initialization
资源在对象构造时取得，在对象析构时释放
```

最简单例子：

```cpp
void f() {
    vector<double> x(1000); // 进入作用域时申请内存
    // 即使这里 throw，也会执行 x 的析构，自动释放内存
}                             // 离开作用域时释放内存
```

它比 C 中“每个 return 路径都手写 free”更可靠。文件、锁、堆内存、KLU 的 symbolic/
numeric 句柄都可以用这个思想管理。

对于 C 库资源，常见做法是在 C++ 类的析构函数中调用该库的释放函数：

```cpp
~Impl() {
    if (numeric != nullptr) {
        klu_free_numeric(&numeric, &common);
    }
}
```

这样无论正常返回还是抛异常，`Impl` 被销毁时都会自动释放 KLU 资源。

## 35. 前向声明、PImpl 与编译隔离

有时一个类的头文件只想公开接口，不想公开它依赖的复杂库类型：

```cpp
class Solver {
private:
    struct Impl;              // 只声明类型存在
    unique_ptr<Impl> impl_;   // 保存实现对象
public:
    Solver();
    ~Solver();
};
```

真正定义放进 `.cpp`：

```cpp
struct Solver::Impl {
    // 大量私有数据、第三方库对象
};
```

这叫 PImpl（pointer to implementation）。它的主要价值是：

- 头文件只暴露稳定的公开接口；
- 改私有实现时，依赖该头文件的代码受到的影响更小；
- 调用方不需要看见第三方库类型。

因为头文件里 `Impl` 还是不完整类型，析构函数通常要在 `.cpp` 中定义：

```cpp
Solver::~Solver() = default;
```

到 `.cpp` 时 `Impl` 已完整，`unique_ptr<Impl>` 才知道怎样销毁它。

## 36. namespace：给名字分组

不同库都可能有 `Matrix`、`solve` 这种常见名字。namespace 用来避免冲突：

```cpp
namespace device {
    struct DiodeModelParams {};
}

device::DiodeModelParams params;
```

`::` 读作“属于”：`device::DiodeModelParams` 是 `device` 名字空间中的类型。

只给当前 `.cpp` 使用、又不想公开的辅助函数可以放入匿名 namespace：

```cpp
namespace {
    bool samePattern(...) { ... }
}
```

它们只在本 `.cpp` 文件内可见。头文件里的公开函数不要放匿名 namespace。

## 37. 固定宽度整数与类型上限

`int` 的大小由平台决定；绝大多数电脑上是 32 位，但语言并不保证。需要和二进制
文件、硬件或第三方 C API 精确对接时，用固定宽度类型：

```cpp
int32_t index;   // 恰好 32 位有符号整数
uint64_t mask;   // 恰好 64 位无符号整数
```

类型范围可从 `numeric_limits` 取得：

```cpp
int32_t maximum = numeric_limits<int32_t>::max();
```

普通 MNA 下标仍可用 `int`；只有接口明确要求“必须 32 位”时，才需要 `int32_t`。

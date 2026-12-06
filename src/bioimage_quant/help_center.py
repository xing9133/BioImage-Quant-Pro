"""Offline Chinese help, included in the executable."""
import tkinter as tk
from tkinter import ttk

TOPICS={
"快速入门":"""1. 左侧选择实验类型。首次使用可在快速开始中载入模拟练习。
2. 打开样本管理，填写分组与独立生物学重复ID，导入该重复下所有视野。
3. 多通道实验逐行分配对应文件，核对通道及视野，点击应用。
4. 设定统一参数，用F5预览，检查原图和分割图。
5. 选择批量分析并指定新结果目录；检查失败记录和质量警告。
6. 需要时逐张人工复核，完成后汇总复核，导出Excel。
模拟练习只用于学习操作，不能用于发表。""",
"文件与通道":"""荧光定量优先使用原始8/16位灰度TIFF，或明确指定CYX TIFF的通道索引（从0开始）。不支持自动选择Z层、时间点或厂商专用格式；应先在原始采集软件中导出所需平面。
颜色染色使用RGB图片。不要把已经伪彩、压缩或调亮的合并图用于原始荧光强度测量。
同一视野的不同通道必须配准且尺寸一致。每个样本ID表示一个独立生物学重复；同一动物的不同视野不是独立样本。
原始文件不修改。任务JSON记录本地路径，移动原图后需要更新路径。""",
"阈值与像素校准":"""颜色阈值、纹理阈值与原始荧光灰度阈值不是同一单位。请按当前实验类型和阴性对照设置，不可照搬不同染色或位深的数值。
像素尺寸为 μm/px，不是物镜倍率；未知时留空。面积、长度将以像素单位输出。
同一批次使用统一且预先确定的参数；不可根据组别期望趋势单独调参。分离粘连对象后应检查过分割与漏检。
ROI选取应预先确定，排除无效组织或标尺，不能为了改变结果选择区域。""",
"常规细胞实验":"""Transwell、克隆形成：颜色候选分割后检查粘连、杂质及膜孔。候选连通区域不一定是单个细胞或克隆。
划痕：用固定或自适应纹理算法识别区域。完全漏检可能被误解为愈合；配对图像须同一视野、相同比例及可比ROI。
EdU：根据DAPI核标签与EdU信号判断核阳性，控制曝光和阴性阈值。零核时阳性率未定义。""",
"免疫荧光与组织染色":"""MFI为原始强度均值，RawIntDen为像素强度总和，CTCF为背景校正后的总强度。注意线性曝光、饱和、背景及批次效应。
核阳性不等同胞质/全细胞阳性。核质比需可信的细胞边界和核掩膜。Pearson和Manders描述二维信号关系，不能证明分子互作。
IHC以组织掩膜为分母，DAB光密度为相对指标；H-score依赖可信细胞掩膜与已校准分级阈值。
油红O、BODIPY与Filipin均为相对染色指标，不直接代表实际胆固醇浓度。""",
"细胞器与功能探针":"""MitoTracker：选择线粒体网络，输入原始灰度通道；骨架与连通结构不是线粒体真实数量，CMXRos受膜电位影响。MitoSOX、DCFH-DA、TMRM/TMRE等可选单通道功能探针，MFI在完整ROI或细胞掩膜内测量。JC-1红/绿，C11-BODIPY绿/红，mt-Keima酸性/中性激发；主图是分子，signal是分母。比值与探针信号均为相对量，需要相应控制。LC3斑点不单独证明自噬通量。""",
"神经科学与蛋白实验":"""小胶质细胞分析需要检查胞体种子、突起粘连和边缘截断；二维骨架及Sholl不能代替三维形态，也不能直接判定激活状态。
Aβ、IBA1、CD68重叠或距离分析不能直接证明吞噬。高尔基树突追踪须检查重叠，树突棘分类为人工标注。
Western blot框选原始条带和局部背景；同泳道同样本归一化，饱和或非正校正信号不可用于有效比值。当前不能替代曝光线性及跨膜校准。""",
"人工复核与结果":"""先运行批量分析，再选择视野打开人工复核。滚轮缩放、右键平移、左键画笔或擦除。可拾取已有标签、新建标签、删除对象及撤销。
保存确认后使用汇总复核；原始分析目录保留。修改ROI或阈值后应重新运行，不能沿用旧复核。
结果Excel中Fields为视野级，Replicates为独立重复级。缺失或不完整重复不填零；仪表盘仅展示描述性结果，不自动计算显著性。
查看manifest.json、methods.txt、掩膜及失败记录。正式统计、方法学和准确性仍需独立验证。""",
"发布状态与隐私":"""这是未签名科研测试版，不是临床诊断软件。核心分析本地执行，无需账号或GPU，原始数据不自动上传。
Windows便携版应解压完整文件夹，不单独移动EXE。安装版测试通过后也仍属于工程预览。
当前只有部分真实图像基准经过验证；各实验需用独立人工参考结果校验。公共分发前须完成许可证及依赖授权审核。"""
}

def explain_error(error):
    s=str(error);q=s.casefold()
    if isinstance(error,FileNotFoundError) or "no such file" in q:return "找不到输入文件。请在样本管理中核对路径；如果原图已移动，重新选择。"
    if "hash mismatch" in q or "source changed" in q:return "原图或分析文件的校验值发生变化。请保留原始目录并重新分析，不要强行复用旧复核。"
    if "shape" in q or "aligned" in q:return "通道或掩膜尺寸不匹配。请确认属于同一视野并正确配准。"
    if "cyx" in q or "tiff series" in q or "yx" in q:return "图像维度或通道格式不受支持。导出原始单平面TIFF或明确指定CYX通道。"
    if "duplicate" in q or "重复" in q:return "发现重复路径、视野编号或跨组重复ID。请核对样本表。"
    if "threshold" in q or "阈值" in q:return "检查阈值范围、原始位深与实验类型。用阴性对照校准参数。"
    if "permission" in q or isinstance(error,PermissionError):return "无法访问文件或保存目录。请选择有写入权限的本地目录，并关闭占用文件的软件。"
    if "invalid literal" in q or "could not convert" in q:return "参数格式不正确。请填写有效数值；小数点使用英文句点。"
    return "检查所选实验、文件及参数。保留下面的原始错误信息用于排查。"

def open_help(parent):
    win=tk.Toplevel(parent);win.title("BioImage Quant Pro · 中文帮助中心");win.geometry("940x660");win.minsize(620,420)
    head=ttk.Frame(win,padding=16);head.pack(fill="x")
    ttk.Label(head,text="中文帮助中心",style="Title.TLabel").pack(anchor="w")
    ttk.Label(head,text="离线指南 · 实验设置 · 常见问题 · 科研质量控制").pack(anchor="w",pady=4)
    body=ttk.Panedwindow(win,orient="horizontal");body.pack(fill="both",expand=True,padx=16,pady=(0,16))
    left=ttk.Frame(body);right=ttk.Frame(body);body.add(left,weight=1);body.add(right,weight=4)
    nav=tk.Listbox(left,exportselection=False,relief="flat",bg="#edf3f8",fg="#182b41",selectbackground="#087e86",selectforeground="white",font=("Microsoft YaHei UI",11),height=8)
    nav.pack(fill="both",expand=True)
    for topic in TOPICS:nav.insert("end",topic)
    content=tk.Text(right,wrap="word",relief="flat",bg="white",fg="#182b41",padx=18,pady=18,font=("Microsoft YaHei UI",11),spacing3=9)
    scrollbar=ttk.Scrollbar(right,command=content.yview);scrollbar.pack(side="right",fill="y");content.pack(fill="both",expand=True);content.configure(yscrollcommand=scrollbar.set)
    def show(ev=None):
        sel=nav.curselection()
        if not sel:return
        key=list(TOPICS)[sel[0]]
        content.configure(state="normal");content.delete("1.0","end");content.insert("1.0",key+"\n\n"+TOPICS[key]);content.configure(state="disabled")
    nav.bind("<<ListboxSelect>>",show);nav.selection_set(0);show()

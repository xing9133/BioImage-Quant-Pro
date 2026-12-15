"""Modern lightweight Tk/ttk desktop workbench. No GPU, network or account needed."""
import copy,json,queue,threading,tempfile,shutil,hashlib
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
from PIL import Image,ImageTk,ImageDraw
from .assay_dialog import DEFAULTS
from .assay_runner import run_job,load_plane,load_rgb_local,visualize
from .assay_review import open_editor
from .demo_tasks import create_demo
from .sample_manager import open_manager
from .ui_icons import icon
from .help_center import open_help,explain_error
from . import __version__
import numpy as np

BG="#f3f6fa";PANEL="#ffffff";NAV="#14263b";INK="#182b41";MUTED="#64748b";ACCENT="#087e86";BORDER="#dbe3ec"
CATEGORIES=[
("常规细胞实验",[("transwell","Transwell 迁移 / 侵袭"),("scratch","细胞划痕"),("scratch_pair","划痕时间点配对"),("colony","克隆形成"),("edu","EdU 增殖"),("tunel","TUNEL 核阳性"),("live_dead","Live/Dead 活死分类")]),
("免疫荧光",[("if","荧光强度与阳性率"),("if_multi","多标志物联合分析"),("coloc","双通道共定位"),("nc","核质比 · 已有掩膜"),("nc_auto","核质比 · 候选分割")]),
("组织与脂质",[("masson","Masson 胶原"),("sirius_red","Sirius Red 胶原"),("nissl","Nissl 尼氏染色"),("ttc","TTC 梗死面积 / 体积"),("sa_beta_gal","SA-β-gal 蓝染面积"),("ihc","IHC 免疫组化"),("ihc_hscore","IHC H-score"),("oil_red_o","Oil Red O"),("bodipy","BODIPY 脂滴"),("filipin","Filipin 胆固醇")]),
("细胞器与功能探针",[("probe_intensity","ROS / 单通道功能探针"),("mitochondria","MitoTracker · 线粒体网络"),("ratio_image","JC-1 / 双通道比值"),("puncta","LC3 / 细胞器斑点"),("tandem","双荧光 LC3 / mito-QC")]),
("神经科学",[("puncta_pair","PSD95 / C1q 斑点关联"),("neurite","MAP2 / 神经突起骨架"),("microglia","小胶质细胞形态"),("abeta","Aβ 斑块"),("amyloid_spatial","Aβ / IBA1 / CD68"),("golgi","高尔基染色")])]
NAMES={key:label for _,items in CATEGORIES for key,label in items}
RGB={"masson","sirius_red","nissl","ttc","sa_beta_gal","transwell","colony","ihc","ihc_hscore","oil_red_o"}
NO_REVIEW={"puncta_pair","live_dead","probe_intensity","ratio_image","coloc","nc","nc_auto","ihc_hscore"}
TITLES={"soma_mode":"胞体识别模式","median_radius":"中值去噪半径 (px)","opening_radius":"开运算半径 (px)","closing_radius":"闭运算半径 (px)","hole_area":"小孔面积阈值 (px²)","max_distance_px":"配对最大中心距离 (px)","live_threshold":"活细胞探针阈值","dead_threshold":"死细胞探针阈值","cell_positive_fraction":"细胞内蓝染阳性比例","section_interval_mm":"切片代表间隔 (mm)","pale_red_excess_max":"苍白区红色差上限","min_brightness":"苍白区亮度下限","red_threshold":"红通道阈值","green_threshold":"绿通道阈值","min_overlap_fraction":"双阳性最小重叠比例","probe":"探针比值类型","background_numerator":"分子通道背景","background_denominator":"分母通道背景","saturation_limit":"饱和像素比例上限","nuclear_mode":"核分割模式","nuclear_otsu_factor":"核 Otsu 倍率","threshold":"阈值","min_area":"最小面积 (px²)","watershed":"分离粘连对象","seed_distance":"种子间距 (px)","pixel_size_um":"像素尺寸 (μm/px)","max_area":"最大面积 (px²)","min_circularity":"最小圆形度","max_circularity":"最大圆形度","engine":"分割算法","positive_threshold":"阳性阈值","nuclear_threshold":"核阈值","background":"背景强度","positive_fraction":"核内阳性像素比例","threshold_a":"A 通道阈值","threshold_b":"B 通道阈值","background_a":"A 背景","background_b":"B 背景","dab_threshold":"DAB OD 阈值","tissue_od_threshold":"组织 OD 阈值","soma_radius":"胞体厚度半径","sholl_step_px":"Sholl 半径间隔 (px)","sholl_max_px":"Sholl 最大半径 (px)","ring_width_px":"环带宽度 (px)","ring_count":"环带数","min_plaque_area":"最小斑块面积","window":"纹理窗口","closing":"闭运算次数","mode":"划痕算法","factor":"自适应阈值系数","orientation":"划痕方向","soma_x":"胞体中心 X","soma_y":"胞体中心 Y","plated_cells":"接种细胞数","thresholds":"H-score 分级阈值","cell_threshold":"细胞体阈值"}
ENUMS={"soma_mode":["fixed","distance_peaks","adaptive_peaks"],"probe":["jc1","c11_bodipy","mitokeima","custom"],"nuclear_mode":["fixed","otsu"],"orientation":["vertical","horizontal"],"engine":["purple","otsu","local","hsv","lab"],"mode":["fixed","multiscale","gradient","entropy","robust_texture"],"count_method":["nuclei_log","regions"]}
PARAM_HELP={"soma_mode":"fixed 原算法；distance_peaks 距离峰；adaptive_peaks 有效ROI自适应阈值与距离峰。候选模式尚需验证。","median_radius":"0关闭；仅用于分割，不修改原图。","opening_radius":"0关闭；可能去除细小目标，需验证。","closing_radius":"0关闭；可能连接邻近细胞，需验证。","hole_area":"0关闭；填充小于阈值的背景孔洞。","max_distance_px":"两通道斑点中心的距离上限；按成像分辨率校准，不等同突触连接。","live_threshold":"主图为活探针，signal为死探针；需独立完整细胞标签。","cell_positive_fraction":"有独立细胞标签时，按细胞内蓝染面积比例分类。","section_interval_mm":"仅对完整切片序列、已校准像素、每片一面、固定代表间隔计算TTC体积。","min_overlap_fraction":"红斑点内绿色阳性面积比例；中间重叠标记不确定。","probe":"jc1 红/绿；c11_bodipy 绿/红；mitokeima 酸性/中性激发。主图=分子，signal=分母；需核对文件。","background_numerator":"主图（分子）的原始背景。","background_denominator":"signal（分母）的原始背景。","saturation_limit":"0–1，超过上限比值留空；不能替代曝光线性验证。","nuclear_mode":"fixed固定核阈值；otsu在有效ROI自动计算核阈值。标志物阳性阈值仍固定。","nuclear_otsu_factor":"Otsu倍率0.1–2；BBBC039参考配置0.8、种子间距14，其他实验需校准。","threshold":"原始强度阈值；紫色分割使用0–1的颜色分数，划痕使用纹理阈值。","min_area":"过滤小对象；应按倍率和真实对象大小校准。","pixel_size_um":"未标定可留空；此时面积和长度只以像素为单位。","positive_threshold":"原始像素值，使用阴性对照确定。","background":"原始背景平均强度；不使用显示增强后的数值。","watershed":"尝试分开粘连对象，须人工检查。","seed_distance":"种子间距越大，通常分离对象越少。","positive_fraction":"0–1；单个核内达到阳性阈值的像素比例。","soma_x":"可留空；Sholl分析需要同时提供胞体X和Y。","thresholds":"三个递增OD阈值，用英文逗号分隔。","mode":"固定阈值或自适应多尺度、梯度、局部熵。","factor":"自适应阈值倍率；使用校准集确定。"}
TITLES.update(threshold_mode="脂滴分割模式",red_mode="红通道分割模式",green_mode="绿通道分割模式",background_window="局部背景窗口 (px)",contrast_floor="最低局部对比度",red_contrast_floor="红通道最低局部对比度",green_contrast_floor="绿通道最低局部对比度",noise_sigma="MAD 噪声倍率",positive_cell_min_droplets="阳性细胞最少脂滴数",red_background="红通道原始背景",green_background="绿通道原始背景")
ENUMS.update({k:["fixed","local_contrast"] for k in ("threshold_mode","red_mode","green_mode")})
TITLES.update(count_method="迁移细胞计数方法",purple_threshold="紫色差分阈值",log_threshold="LoG 核中心检测阈值",center_intensity_max="核中心绿色强度上限",local_contrast_min="核中心局部对比度下限")
TITLES.update(nuclear_smoothing_sigma="DAPI 平滑系数 (px)",marker_smoothing_sigma="胞体标记平滑系数 (px)",cytoplasm_inner_distance="胞质内侧距离 (px)",cytoplasm_outer_distance="胞质外侧距离 (px)",border_margin="边缘核排除距离 (px)",min_cytoplasmic_area="最小胞质面积 (px²)")
PARAM_HELP.update(nuclear_smoothing_sigma="先对DAPI平滑再分核；按核大小和原始图像校准，0关闭。",marker_smoothing_sigma="先平滑鬼笔环肽/胞体标记，降低散点和断裂影响；0关闭。",cytoplasm_inner_distance="核边缘向外跳过的像素数，避开核周过渡区。",cytoplasm_outer_distance="核边缘向外的最大候选距离；该区域仍需标记通道支持。",border_margin="排除中心距图像或ROI边缘小于该值的部分核，避免不完整轮廓进入统计。",min_cytoplasmic_area="低于该面积的核不计算核质比；用于排除几像素的假胞质。")
PARAM_HELP.update(count_method="nuclei_log 按暗核中心计数；regions 按染色区域分割计数。",purple_threshold="RGB 紫色差分阈值，默认 20；请检查染色变化。",log_threshold="LoG 空间响应阈值；值越高，检出的候选核越少。",center_intensity_max="核中心绿色平均强度上限，8-bit 单位。",local_contrast_min="核周围必须比核中心更亮；值越高筛选越严格。")
PARAM_HELP.update({k:"fixed 保留固定阈值；local_contrast 使用局部背景校正和原始强度下限。" for k in ("threshold_mode","red_mode","green_mode")})
PARAM_HELP.update(background_window="奇数3–101；窗口应大于待识别斑点，依据校准图确定。",noise_sigma="稳健残差噪声倍率0–10；越大越严格。",positive_cell_min_droplets="需独立完整细胞标签；按指定最少脂滴数计算候选阳性率。")
PARAM_HELP.update({k:"原始8/16-bit强度单位；需使用校准图设定，非通用阈值。" for k in ("contrast_floor","red_contrast_floor","green_contrast_floor","red_background","green_background")})
# Include useful optional controls that were missing from old templates.
def defaults(assay):
    d=copy.deepcopy(DEFAULTS[assay])
    if assay in ("transwell","colony"):
        from dataclasses import asdict
        from .core import Parameters
        d["parameters"]=asdict(Parameters(**d["parameters"]))
    if assay in ("scratch","scratch_pair"):d.update(mode="fixed",factor=1.)
    if assay in ("edu","if","if_multi","tunel"):
        d.update(nuclear_mode="fixed",nuclear_otsu_factor=.8)
        d.setdefault("seed_distance",8);d.setdefault("watershed",True)
    return d

def flatten(d,prefix=()):
    for k,v in d.items():
        if isinstance(v,dict):yield from flatten(v,prefix+(k,))
        else:yield prefix+(k,),v

def put(d,path,v):
    for k in path[:-1]:d=d.setdefault(k,{})
    d[path[-1]]=v

def parse_value(value,original,path):
    if isinstance(original,bool):return bool(value)
    text=str(value).strip()
    if original is None:
        if not text:return None
        return int(text) if path[-1] in ("max_area","plated_cells","soma_x","soma_y") else float(text)
    if isinstance(original,int):return int(text)
    if isinstance(original,float):return float(text)
    if isinstance(original,list):
        return [float(x.strip()) for x in text.split(",")]
    return text

def setup_style(root):
    style=ttk.Style(root);style.theme_use("clam")
    root.configure(bg=BG)
    root.option_add("*Font",("Microsoft YaHei UI" if __import__("sys").platform=="win32" else "Sans",10))
    style.configure("TFrame",background=BG);style.configure("Card.TFrame",background=PANEL)
    style.configure("TLabel",background=BG,foreground=INK)
    style.configure("Card.TLabel",background=PANEL,foreground=INK)
    style.configure("Muted.TLabel",background=PANEL,foreground=MUTED)
    style.configure("Title.TLabel",background=BG,foreground=INK,font=("Microsoft YaHei UI",21,"bold"))
    style.configure("Section.TLabel",background=PANEL,foreground=INK,font=("Microsoft YaHei UI",11,"bold"))
    style.configure("TButton",padding=(9,6),background=PANEL,foreground=INK,bordercolor=BORDER,relief="flat")
    style.map("TButton",background=[("active","#e6edf5")])
    style.configure("Accent.TButton",background=ACCENT,foreground="white",bordercolor=ACCENT)
    style.map("Accent.TButton",background=[("disabled","#91afb3"),("active","#096b73")],foreground=[("disabled","#e6ecec")])
    style.configure("Treeview",background=PANEL,fieldbackground=PANEL,foreground=INK,rowheight=27,borderwidth=0)
    style.configure("Treeview.Heading",background="#e8eef5",foreground=INK,padding=7,relief="flat")
    style.map("Treeview",background=[("selected","#d9edf0")],foreground=[("selected",INK)])
    style.configure("TEntry",padding=5,fieldbackground=PANEL)
    style.configure("TCombobox",padding=5,fieldbackground=PANEL)
    style.configure("TNotebook",background=PANEL,borderwidth=0)
    style.configure("TNotebook.Tab",padding=(14,8))
    style.configure("TProgressbar",background=ACCENT,troughcolor="#e2e8f0",borderwidth=0)

class Workbench:
    def __init__(self,root):
        self.root=root;setup_style(root)
        root.title("BioImage Quant Pro | 科研图像定量工作站")
        root.geometry(f"{min(1440,root.winfo_screenwidth()-60)}x{min(880,root.winfo_screenheight()-100)}");root.minsize(960,600)
        self.assay="transwell";self.cases=[];self.fields={};self.settings=defaults(self.assay)
        self.events=queue.Queue();self.busy=False;self.result_dir=None;self.preview_dir=None;self.photo=None;self.preview_image=None;self.output_map={};self.work_buttons=[];self.zoom=1.;self.pan=[0.,0.];self.drag=None;self.click_origin=None;self.click_moved=False;self.object_cache=None;self.object_hit=None;self.object_window=None;self.display_folder=None;self.preview_index=None;self.preview_signature=None;self.summary_text=None;self.ai_review_busy=False;self.siwc_login_busy=False;self.ai_review_window=None;self.last_ai_review_doc=None
        self.tmp=tempfile.TemporaryDirectory(prefix="bioimage-preview-")
        self.result_preview_mode=False;self.result_exported=False
        from .display_cache import DisplayCache
        self.display_cache=DisplayCache();self.cancel_event=None
        self.auto_preview=tk.BooleanVar(value=False);self.preview_timer=None;self.running_kind=None;self.running_preview_signature=None;self.last_preview_attempt=None;self.last_preview_output=None;self.auto_delay_ms=500;self.threshold_slider=None;self.threshold_slider_path=None;self.slider_sync=False;self.primary_max=255.
        self.parameter_lock=None;self.calibration_output=None;self.recommendation=None;self.show_advanced=tk.BooleanVar(value=False)
        self.status=tk.StringVar(value="就绪 · 本地 CPU · 原始图片不修改")
        self.progress=tk.DoubleVar(value=0)
        root.grid_columnconfigure(0,weight=1);root.grid_rowconfigure(0,weight=1)
        self.main_split=ttk.Panedwindow(root,orient="horizontal")
        self.main_split.grid(row=0,column=0,sticky="nsew")
        nav=tk.Frame(self.main_split,bg=NAV,width=240);nav.grid_propagate(False)
        tk.Label(nav,text="BIOIMAGE",bg=NAV,fg="#70d2d4",font=("Arial",12,"bold"),anchor="w").pack(fill="x",padx=18,pady=(22,1))
        tk.Label(nav,text="Quant Pro",bg=NAV,fg="white",font=("Arial",21,"bold"),anchor="w").pack(fill="x",padx=18)
        tk.Label(nav,text="科研图像定量工作站",bg=NAV,fg="#c4d4e4",anchor="w").pack(fill="x",padx=18,pady=(3,16))
        navscroll=ttk.Scrollbar(nav,orient="vertical");navscroll.pack(side="right",fill="y")
        navcanvas=tk.Canvas(nav,bg=NAV,highlightthickness=0,yscrollcommand=navscroll.set);navcanvas.pack(fill="both",expand=True)
        navscroll.configure(command=navcanvas.yview)
        menu=tk.Frame(navcanvas,bg=NAV);nid=navcanvas.create_window((0,0),window=menu,anchor="nw")
        menu.bind("<Configure>",lambda e:navcanvas.configure(scrollregion=navcanvas.bbox("all")))
        def resize_navigation(event):
            width=max(160,event.width)
            navcanvas.itemconfigure(nid,width=width)
            wrap=max(115,width-52)
            for button in self.nav_buttons.values():
                button.configure(wraplength=wrap)
            for button in menu.winfo_children():
                if isinstance(button,tk.Button):
                    button.configure(wraplength=max(115,width-38))
        navcanvas.bind("<Configure>",resize_navigation)
        navcanvas.bind("<Enter>",lambda e:navcanvas.bind_all("<MouseWheel>",lambda q:navcanvas.yview_scroll(-int(q.delta/120),"units")))
        navcanvas.bind("<Leave>",lambda e:navcanvas.unbind_all("<MouseWheel>"))
        navcanvas.bind("<Button-4>",lambda e:navcanvas.yview_scroll(-3,"units"));navcanvas.bind("<Button-5>",lambda e:navcanvas.yview_scroll(3,"units"))
        self.nav_buttons={};self.icons={};self.nav_sections={}
        def toggle(section,heading,title):
            if section.winfo_manager():section.pack_forget();heading.configure(text="▸  "+title)
            else:section.pack(fill="x",after=heading);heading.configure(text="▾  "+title)
        tk.Button(menu,text="  首页 / 快速开始",anchor="w",relief="flat",bd=0,highlightthickness=0,padx=12,pady=10,bg="#20566a",fg="white",activebackground="#25435c",command=lambda:self.safe(self.home)).pack(fill="x",padx=8,pady=(0,6))
        tk.Button(menu,text="  算法管理中心",anchor="w",relief="flat",bd=0,highlightthickness=0,padx=12,pady=10,bg="#20566a",fg="white",activebackground="#25435c",command=lambda:self.safe(self.algorithm_center)).pack(fill="x",padx=8,pady=(0,6))
        tk.Button(menu,text="  AI优化与验证中心",anchor="w",relief="flat",bd=0,highlightthickness=0,padx=12,pady=10,bg="#20566a",fg="white",activebackground="#25435c",command=lambda:self.safe(self.optimization_hub)).pack(fill="x",padx=8,pady=(0,6))
        for cat,items in CATEGORIES:
            section=tk.Frame(menu,bg=NAV)
            heading=tk.Button(menu,text="▾  "+cat,bg=NAV,fg="#a4bbce",activebackground=NAV,activeforeground="white",anchor="w",relief="flat",bd=0,highlightthickness=0,padx=14,pady=8,font=("Microsoft YaHei UI",9,"bold"))
            heading.configure(command=lambda s=section,h=heading,t=cat:toggle(s,h,t));heading.pack(fill="x");section.pack(fill="x");self.nav_sections[cat]=section
            for key,name in items:
                b=tk.Button(section,text=name,anchor="w",wraplength=155,relief="flat",bd=0,highlightthickness=0,padx=16,pady=5,bg=NAV,fg="#e2edf6",activebackground="#25435c",activeforeground="white",command=lambda k=key:self.switch(k))
                b.pack(fill="x",padx=6);self.nav_buttons[key]=b
        tk.Label(menu,text="蛋白与手工标注",bg=NAV,fg="#8ca6bc",anchor="w").pack(fill="x",padx=16,pady=(12,4))
        for key,name in (("western","Western blot"),("spines","树突棘标注")):
            tk.Button(menu,text=name,bg=NAV,fg="#e2edf6",relief="flat",bd=0,highlightthickness=0,anchor="w",padx=16,pady=5,command=lambda k=key:self.annotation(k)).pack(fill="x",padx=6)
        tk.Label(nav,text=f"CPU · 免费研究预览版\n{__version__}",bg=NAV,fg="#8ca6bc",justify="left",anchor="w").pack(fill="x",padx=18,pady=14)
        main=ttk.Frame(self.main_split,padding=16);main.columnconfigure(0,weight=1);main.rowconfigure(2,weight=1)
        main.configure(width=680)
        self.main_split.add(nav,weight=0)
        self.main_split.add(main,weight=1)
        def place_initial_sash(event=None):
            if self.main_split.winfo_width()<=0:return
            self.main_split.sashpos(0,min(240,max(190,self.main_split.winfo_width()-680)))
            self.main_split.unbind("<Configure>",configure_id)
        configure_id=self.main_split.bind("<Configure>",place_initial_sash,add="+")
        header=ttk.Frame(main);header.grid(row=0,column=0,sticky="ew")
        self.title=ttk.Label(header,text=NAMES[self.assay],style="Title.TLabel");self.title.pack(side="left")
        ttk.Button(header,text="中文帮助",command=lambda:self.safe(lambda:open_help(self.root))).pack(side="right")
        ttk.Label(header,text="本地 CPU  ·  研究预览",foreground=MUTED).pack(side="right",padx=10)
        toolbar=ttk.Frame(main);toolbar.grid(row=1,column=0,sticky="ew",pady=(12,12))
        for label,fn in [("打开任务",self.load),("导入BioSlide",self.import_bioslide),("保存任务",self.save),("样本管理",self.add),("载入结果",self.load_result)]:
            self.button(toolbar,label,fn).pack(side="left",padx=(0,5))
        self.button(toolbar,"运行批量分析",self.run,True).pack(side="right")
        split=ttk.Panedwindow(main,orient="horizontal");split.grid(row=2,column=0,sticky="nsew")
        center=ttk.Frame(split,style="Card.TFrame",padding=10);params=ttk.Frame(split,style="Card.TFrame",padding=10)
        split.add(center,weight=4);split.add(params,weight=2)
        center.columnconfigure(0,weight=1);center.rowconfigure(1,weight=4,minsize=140);center.rowconfigure(3,weight=1)
        tools=ttk.Frame(center,style="Card.TFrame");tools.grid(row=0,column=0,sticky="ew")
        ttk.Label(tools,text="图像工作区",style="Section.TLabel").pack(side="left")
        self.view=tk.StringVar(value="原图")
        box=ttk.Combobox(tools,textvariable=self.view,values=["原图","分割叠加","双图对照","二值掩膜","骨架 / 合并","结果摘要"],state="readonly",width=14);box.pack(side="right");box.bind("<<ComboboxSelected>>",lambda e:self.safe(self.show_view))
        self.button(tools,"ROI",self.set_roi).pack(side="right",padx=3)
        self.button(tools,"局部预览",self.local_preview).pack(side="right",padx=3)
        self.button(tools,"多通道",self.open_channel_inspector).pack(side="right",padx=3)
        ttk.Button(tools,text="适应窗口",command=self.fit).pack(side="right",padx=3)
        ttk.Button(tools,text="＋",width=3,command=lambda:self.change_zoom(1.25)).pack(side="right")
        ttk.Button(tools,text="−",width=3,command=lambda:self.change_zoom(.8)).pack(side="right")
        self.canvas=tk.Canvas(center,bg="#182431",highlightthickness=0,height=180);self.canvas.grid(row=1,column=0,sticky="nsew",pady=(8,5));self.canvas.bind("<Configure>",lambda e:self.render())
        self.canvas.bind("<MouseWheel>",lambda e:self.change_zoom(1.25 if e.delta>0 else .8));self.canvas.bind("<Button-4>",lambda e:self.change_zoom(1.25));self.canvas.bind("<Button-5>",lambda e:self.change_zoom(.8))
        self.canvas.bind("<ButtonPress-1>",self.pan_start);self.canvas.bind("<B1-Motion>",self.pan_move);self.canvas.bind("<ButtonRelease-1>",self.pan_end)
        self.caption=ttk.Label(center,text="添加样本后选择一张图片",style="Muted.TLabel");self.caption.grid(row=2,column=0,sticky="ew")
        self.center_tabs=ttk.Notebook(center)
        self.center_tabs.grid(row=3,column=0,sticky="nsew",pady=(5,0))
        sample_tab=ttk.Frame(self.center_tabs,style="Card.TFrame",padding=4)
        results_tab=ttk.Frame(self.center_tabs,style="Card.TFrame",padding=4)
        self.center_tabs.add(sample_tab,text="样本列表")
        self.center_tabs.add(results_tab,text="分析结果")
        self.sample_tab=sample_tab;self.results_tab=results_tab
        sample_tab.columnconfigure(0,weight=1);sample_tab.rowconfigure(1,weight=1)
        actions=ttk.Frame(sample_tab,style="Card.TFrame");actions.grid(row=0,column=0,sticky="ew",pady=(0,4))
        ttk.Label(actions,text="样本列表",style="Section.TLabel").pack(side="left")
        for label,fn in [("预览分割",self.preview),("人工复核",self.review),("汇总复核",self.consolidate),("移除",self.remove)]:
            self.button(actions,label,fn).pack(side="right",padx=3)
        self.tree=ttk.Treeview(sample_tab,columns=("group","rep","field","file","state"),show="headings",selectmode="browse",height=3)
        for k,label,w in [("group","分组",78),("rep","重复ID",80),("field","视野",55),("file","图片",230),("state","状态",80)]:
            self.tree.heading(k,text=label);self.tree.column(k,width=w,stretch=k=="file")
        self.tree.grid(row=1,column=0,sticky="nsew");
        self.tree.tag_configure("even",background="#f3f7fa");self.tree.bind("<<TreeviewSelect>>",lambda e:self.selected_changed())
        results_tab.columnconfigure(0,weight=1);results_tab.rowconfigure(2,weight=1)
        self.analysis_results_summary=tk.StringVar(value="运行单视野预览或批量分析后，在此检查指标与质量提示。")
        ttk.Label(results_tab,textvariable=self.analysis_results_summary,style="Muted.TLabel",wraplength=900).grid(row=0,column=0,sticky="ew",pady=(1,5))
        result_actions=ttk.Frame(results_tab,style="Card.TFrame");result_actions.grid(row=1,column=0,sticky="ew",pady=(0,4))
        self.export_analysis_button=ttk.Button(result_actions,text="导出已核查结果",command=self.export_analysis_results,state="disabled",style="Accent.TButton")
        self.export_analysis_button.pack(side="left")
        self.ai_review_button=ttk.Button(result_actions,text="ChatGPT 复核分析结果",command=self.open_ai_result_review,state="disabled")
        self.ai_review_button.pack(side="left",padx=(6,0))
        ttk.Label(result_actions,text="预览仅供检查；正式结果在确认后导出完整结果目录。",style="Muted.TLabel").pack(side="left",padx=10)
        self.analysis_results_tree=ttk.Treeview(results_tab,columns=("group","rep","field","metric","value"),show="headings",selectmode="browse",height=3)
        for k,label,w in (("group","分组",75),("rep","重复ID",85),("field","视野",65),("metric","指标",190),("value","测量值 / 提示",250)):
            self.analysis_results_tree.heading(k,text=label);self.analysis_results_tree.column(k,width=w,stretch=k in ("metric","value"))
        self.analysis_results_tree.grid(row=2,column=0,sticky="nsew")
        results_y=ttk.Scrollbar(results_tab,orient="vertical",command=self.analysis_results_tree.yview);results_y.grid(row=2,column=1,sticky="ns")
        results_x=ttk.Scrollbar(results_tab,orient="horizontal",command=self.analysis_results_tree.xview);results_x.grid(row=3,column=0,sticky="ew")
        self.analysis_results_tree.configure(yscrollcommand=results_y.set,xscrollcommand=results_x.set)
        params.columnconfigure(0,weight=1);params.rowconfigure(2,weight=1)
        ttk.Label(params,text="分析参数",style="Section.TLabel").grid(row=0,column=0,sticky="w")
        ttk.Label(params,text="统一参数 · 原始强度单位 · 先用对照校准",style="Muted.TLabel",wraplength=270).grid(row=1,column=0,sticky="ew",pady=(5,8))
        body=ttk.Frame(params,style="Card.TFrame");body.grid(row=2,column=0,sticky="nsew");body.columnconfigure(0,weight=1);body.rowconfigure(0,weight=1)
        self.formcanvas=tk.Canvas(body,bg=PANEL,highlightthickness=0,width=300);self.formcanvas.grid(row=0,column=0,sticky="nsew")
        scroll=ttk.Scrollbar(body,orient="vertical",command=self.formcanvas.yview);scroll.grid(row=0,column=1,sticky="ns")
        self.formcanvas.configure(yscrollcommand=scroll.set)
        self.form=ttk.Frame(self.formcanvas,style="Card.TFrame",padding=4);self.fid=self.formcanvas.create_window((0,0),window=self.form,anchor="nw")
        self.form.bind("<Configure>",lambda e:self.formcanvas.configure(scrollregion=self.formcanvas.bbox("all")))
        self.formcanvas.bind("<Configure>",lambda e:self.formcanvas.itemconfigure(self.fid,width=e.width))
        self.formcanvas.bind("<Enter>",lambda e:self.formcanvas.bind_all("<MouseWheel>",lambda q:self.formcanvas.yview_scroll(-int(q.delta/120),"units")))
        self.formcanvas.bind("<Leave>",lambda e:self.formcanvas.unbind_all("<MouseWheel>"))
        preview_controls=ttk.Frame(params,style="Card.TFrame");preview_controls.grid(row=3,column=0,sticky="ew",pady=(6,3))
        self.button(preview_controls,"智能推荐并预览",self.recommend_parameters,True).pack(fill="x",pady=(0,3))
        self.adaptive_lab_button=self.button(preview_controls,"AI自适应校准实验室",self.adaptive_lab)
        self.adaptive_lab_button.pack(fill="x",pady=(0,3))
        ttk.Label(preview_controls,text="当前支持：Transwell、克隆形成",style="Muted.TLabel",wraplength=270).pack(anchor="w",pady=(0,3))
        self.button(preview_controls,"多图联合校准",self.open_calibration).pack(fill="x",pady=(0,3))
        ttk.Checkbutton(preview_controls,text="自动预览（调参后更新）",variable=self.auto_preview,command=self.toggle_auto_preview).pack(anchor="w")
        quick=ttk.Frame(preview_controls);quick.pack(fill="x",pady=(3,0))
        self.button(quick,"强度直方图 / 阈值",self.open_histogram).pack(side="left",expand=True,fill="x")
        self.button(quick,"恢复默认参数",self.reset).pack(side="left",expand=True,fill="x")
        self.more_tools=tk.BooleanVar(value=False)
        self.extra_tools=ttk.Frame(preview_controls,style="Card.TFrame")
        def toggle_tools():
            if self.more_tools.get():self.extra_tools.pack(fill="x",pady=(3,0))
            else:self.extra_tools.pack_forget()
        ttk.Checkbutton(preview_controls,text="更多工具 / 预设与结果",variable=self.more_tools,command=toggle_tools).pack(anchor="w",pady=(4,0))
        preset_row=ttk.Frame(self.extra_tools);preset_row.pack(fill="x")
        self.button(preset_row,"保存预设",self.export_preset).pack(side="left",expand=True,fill="x")
        self.button(preset_row,"加载预设",self.import_preset).pack(side="left",expand=True,fill="x")
        self.button(self.extra_tools,"解除参数锁定",self.unlock_parameters).pack(fill="x")
        tools_grid=ttk.Frame(self.extra_tools);tools_grid.pack(fill="x")
        tools_grid.columnconfigure(0,weight=1);tools_grid.columnconfigure(1,weight=1)
        for idx,(label,fn) in enumerate((("打开结果目录",self.open_output),("结果仪表盘",self.dashboard),("参考掩膜误差分析",self.reference_diagnostics),("人工校正反馈入库",self.capture_feedback))):
            self.button(tools_grid,label,fn).grid(row=idx//2,column=idx%2,sticky="ew",padx=1,pady=1)
        foot=ttk.Frame(main);foot.grid(row=3,column=0,sticky="ew",pady=(10,0));foot.columnconfigure(0,weight=1)
        ttk.Label(foot,textvariable=self.status,wraplength=760).grid(row=0,column=0,sticky="w")
        ttk.Progressbar(foot,variable=self.progress,maximum=100,length=160).grid(row=0,column=1,sticky="e")
        self.cancel_button=ttk.Button(foot,text="停止批次",command=self.cancel_batch,state="disabled");self.cancel_button.grid(row=0,column=2,padx=(8,0),sticky="e")
        self.make_form();self.highlight();self.refresh();root.after(100,self.poll);root.protocol("WM_DELETE_WINDOW",self.close)
        root.bind("<Control-o>",lambda e:self.safe(self.load));root.bind("<Control-s>",lambda e:self.safe(self.save));root.bind("<F5>",lambda e:self.safe(self.preview));root.bind("<F1>",lambda e:self.safe(lambda:open_help(root)))
    def button(self,parent,text,fn,accent=False):
        b=ttk.Button(parent,text=text,style="Accent.TButton" if accent else "TButton",command=lambda:self.safe(fn));self.work_buttons.append(b)
        name={"打开任务":"open","保存任务":"save","样本管理":"add","运行批量分析":"run","预览分割":"preview","人工复核":"review","载入结果":"open"}.get(text)
        if name:
            key=(name,accent)
            if key not in self.icons:self.icons[key]=icon(name,"#ffffff" if accent else "#29445a")
            b.configure(image=self.icons[key],compound="left")
        return b
    def safe(self,fn):
        if self.busy:return
        try:fn()
        except Exception as e:messagebox.showerror("操作失败",explain_error(e)+"\n\n技术信息："+str(e),parent=self.root)
    def highlight(self):
        for k,b in self.nav_buttons.items():b.configure(bg="#20566a" if k==self.assay else NAV)
    def switch(self,k):
        if self.busy or k==self.assay:return
        if self.cases and not messagebox.askyesno("切换实验","当前样本列表将清空，请先保存任务。继续？",parent=self.root):return
        self.parameter_lock=None;self.recommendation=None;self.assay=k;self.cases=[];self.settings=defaults(k);self.result_dir=None;self.output_map={};self.preview_dir=None
        self.title.configure(text=NAMES[k]);self.highlight();self.make_form();self.refresh()
    def home(self):
        win=tk.Toplevel(self.root);win.title("BioImage Quant Pro · 快速开始");win.configure(bg=BG);win.geometry("860x660");win.minsize(650,520)
        body=ttk.Frame(win,padding=24);body.pack(fill="both",expand=True)
        ttk.Label(body,text="让科研图像定量更简单",style="Title.TLabel").pack(anchor="w")
        ttk.Label(body,text="免费研究预览 · 离线 CPU · 保留原始数据与分析记录",foreground=MUTED).pack(anchor="w",pady=(5,20))
        for n,title,desc in [("01","选择实验","按实验类型选择模块，导入同一生物学重复的图像。"),("02","校准参数","用代表性对照图预览分割，再统一参数批量运行。"),("03","复核与导出","检查标签及质量警告，保存复核记录，重新汇总Excel。")]:
            card=ttk.Frame(body,style="Card.TFrame",padding=14);card.pack(fill="x",pady=5)
            ttk.Label(card,text=n+"  "+title,style="Section.TLabel").pack(anchor="w");ttk.Label(card,text=desc,style="Muted.TLabel",wraplength=700).pack(anchor="w",pady=4)
        ttk.Label(body,text="内置练习（人工生成的演示图，不是实验数据）",foreground=MUTED).pack(anchor="w",pady=(15,6))
        buttons=ttk.Frame(body);buttons.pack(fill="x")
        def demo(key):
            try:
                if self.busy:return
                if self.cases and not messagebox.askyesno("载入演示","替换当前任务？请先保存。",parent=win):return
                directory=filedialog.askdirectory(parent=win,title="选择演示数据保存位置（文件将保留）")
                if not directory:return
                job=create_demo(Path(directory)/datetime.now().strftime("SYNTHETIC_demo_%Y%m%d_%H%M%S_%f"),key)
                self.apply_job(job);self.status.set("已载入模拟练习；F5预览分割。不得用于发表。");win.destroy()
            except Exception as ex:messagebox.showerror("演示加载失败",str(ex),parent=win)
        for key,title in (("transwell","Transwell 练习"),("edu","EdU 双通道练习"),("microglia","骨架与 Sholl 练习")):
            ttk.Button(buttons,text=title,command=lambda k=key:demo(k)).pack(side="left",padx=(0,6))
        ttk.Label(body,text="快捷键：Ctrl+O 打开任务 · Ctrl+S 保存任务 · F5 预览分割",foreground=MUTED).pack(anchor="w",pady=(20,5))
        ttk.Label(body,text="结果为候选定量，真实科研图像需验证。软件不做诊断，也不会修改原图。",foreground=MUTED,wraplength=720).pack(anchor="w")
        ttk.Button(body,text="进入工作区",style="Accent.TButton",command=win.destroy).pack(anchor="e",pady=10)
    def make_form(self):
        for w in self.form.winfo_children():w.destroy()
        self.fields={};self.threshold_slider=None;self.threshold_slider_path=None;self.slider_sync=False
        paths=dict(flatten(self.settings))
        basic={"threshold","threshold_a","threshold_b","red_threshold","green_threshold","abeta_threshold","iba1_threshold","cd68_threshold","nuclear_threshold","positive_threshold","cell_threshold","live_threshold","dead_threshold","min_area","min_plaque_area","pixel_size_um","watershed","positive_fraction","min_overlap_fraction","engine","mode","soma_mode","threshold_mode","nuclear_mode","probe","background","background_a","background_b","count_method","purple_threshold","log_threshold","center_intensity_max","local_contrast_min"}
        common=ttk.Frame(self.form,style="Card.TFrame");common.pack(fill="x")
        ttk.Checkbutton(self.form,text="高级参数（展开全部）",variable=self.show_advanced,command=self.toggle_advanced).pack(anchor="w",pady=(10,2))
        self.advanced_frame=ttk.Frame(self.form,style="Card.TFrame")
        primary=next((k for k in (("parameters","threshold"),("threshold",),("red_threshold",),("threshold_a",),("abeta_threshold",),("nuclear_threshold",)) if k in paths and type(paths[k]) in (int,float)),None)
        for path,value in flatten(self.settings):
            parent=common if path[-1] in basic or path==primary or path[0]=="marker_settings" else self.advanced_frame
            label=TITLES.get(path[-1],path[-1]);prefix=" / ".join(path[:-1])
            if prefix and path[0]!="parameters":label=prefix+" / "+label
            log_count_mode=self.assay=="transwell" and self.settings.get("count_method")=="nuclei_log"
            inactive_log_parameter=log_count_mode and path[0]=="parameters" and path[-1] in {"threshold","engine","watershed","seed_distance","median_radius","opening_radius","closing_radius","hole_area"}
            if inactive_log_parameter:parent=self.advanced_frame
            ttk.Label(parent,text=label,style="Card.TLabel",wraplength=260).pack(anchor="w",pady=(7,2))
            if isinstance(value,bool):
                v=tk.BooleanVar(value=value);ttk.Checkbutton(parent,text="启用",variable=v).pack(anchor="w")
            else:
                v=tk.StringVar(value="" if value is None else ", ".join(map(str,value)) if isinstance(value,list) else str(value))
                if path[-1] in ENUMS:ttk.Combobox(parent,textvariable=v,values=ENUMS[path[-1]],state="readonly").pack(fill="x")
                else:ttk.Entry(parent,textvariable=v).pack(fill="x")
            self.fields[path]=(v,value)
            if path==primary:
                self.threshold_slider_path=path
                self.threshold_slider=ttk.Scale(parent,orient="horizontal",from_=0,to=1,command=self.slider_changed)
                self.threshold_slider.pack(fill="x",pady=(3,0));self.sync_slider()
            hint=PARAM_HELP.get(path[-1])
            if inactive_log_parameter:hint="LoG 核中心计数模式下不使用此参数；切换到 regions 后生效。"
            if hint:ttk.Label(parent,text=hint,style="Muted.TLabel",wraplength=250).pack(anchor="w",pady=(2,2))
            v.trace_add("write",lambda *args:self.parameters_changed())
        self.toggle_advanced();self.formcanvas.yview_moveto(0)
    def toggle_advanced(self):
        if self.show_advanced.get():self.advanced_frame.pack(fill="x")
        else:self.advanced_frame.pack_forget()
    def sync_slider(self):
        if self.threshold_slider is None or self.threshold_slider_path not in self.fields:return
        var,original=self.fields[self.threshold_slider_path]
        try:v=float(var.get())
        except (ValueError,TypeError):return
        if not np.isfinite(v):return
        normalized=self.assay in ("transwell","colony","scratch","scratch_pair")
        upper=1. if normalized else max(255.,self.primary_max,v,1.)
        lower=.001 if self.assay in ("transwell","colony") else 0.
        self.slider_sync=True
        try:
            self.threshold_slider.configure(from_=lower,to=upper)
            self.threshold_slider.set(min(upper,max(lower,v)))
        finally:self.slider_sync=False
    def slider_changed(self,raw):
        if self.slider_sync or self.threshold_slider_path not in self.fields:return
        var,original=self.fields[self.threshold_slider_path];v=float(raw)
        if self.assay in ("transwell","colony","scratch","scratch_pair"):value=f"{v:.4f}"
        elif isinstance(original,int):value=str(int(round(v)))
        else:value=f"{v:.2f}"
        if var.get()!=value:var.set(value)
    def cancel_preview_timer(self):
        if self.preview_timer is not None:
            self.root.after_cancel(self.preview_timer);self.preview_timer=None
    def selected_job(self):
        i=self.selected()
        if i is None:return None
        d=self.config();d.pop("parameter_lock",None);d["cases"]=[d["cases"][i]]
        return d
    def current_preview_signature(self):
        try:
            d=self.selected_job()
            return json.dumps(d,sort_keys=True,allow_nan=False) if d else None
        except Exception:return None
    def invalidate_preview(self):
        self.preview_signature=None;self.preview_dir=None;self.preview_index=None
        self.clear_object_selection();self.display_folder=None
        self.cancel_preview_timer()
        if getattr(self,"result_preview_mode",False):
            self._clear_analysis_results("参数或视野已变化 · 请重新预览后查看候选结果。")
    def toggle_auto_preview(self):
        self.cancel_preview_timer()
        if self.auto_preview.get():
            self.last_preview_attempt=None;self.schedule_preview()
    def schedule_preview(self):
        self.cancel_preview_timer()
        if not self.auto_preview.get() or self.selected() is None or self.busy:return
        try:d=self.selected_job()
        except Exception:
            self.status.set("请完成有效参数输入 · 暂停自动预览");return
        if d["settings"].get("source_plugin") is not None or d["settings"].get("pair_sources") is not None:
            self.status.set("自定义源码需手动 F5 预览并确认 Docker 授权");return
        sig=self.current_preview_signature()
        if not sig or sig==self.preview_signature or sig==self.last_preview_attempt:return
        self.preview_timer=self.root.after(self.auto_delay_ms,self.auto_preview_fire)
    def auto_preview_fire(self):
        self.preview_timer=None
        if self.busy or not self.auto_preview.get():return
        try:self.preview(automatic=True)
        except Exception as exc:self.status.set("自动预览失败 · "+str(exc)[:160])
    def parameters_changed(self):
        self.sync_slider();self.invalidate_preview()
        if self.view.get()!="原图":
            self.view.set("原图");self.preview_image=None
            if not self.busy:self.safe(self.show_view)
            else:self.render()
        if not self.busy:self.status.set("参数已修改 · "+("等待自动预览" if self.auto_preview.get() else "请重新预览")+"；既有批次保留原参数")
        self.schedule_preview()
    def reset(self):
        self.recommendation=None;self.settings=defaults(self.assay);self.make_form();self.parameters_changed()
    def config(self):
        d=copy.deepcopy(self.settings)
        for path,(v,original) in self.fields.items():put(d,path,parse_value(v.get(),original,path))
        # Validate numeric finiteness at serialization boundary.
        result={"schema":1,"assay":self.assay,"settings":d,"cases":copy.deepcopy(self.cases)}
        rec=self.recommendation
        if rec and rec.get("assay")==self.assay and rec.get("settings")==d and rec.get("case") in self.cases:result["initial_parameter_suggestion"]=copy.deepcopy(rec)
        if self.parameter_lock is not None:result["parameter_lock"]=copy.deepcopy(self.parameter_lock)
        json.dumps(result,allow_nan=False)
        return result
    def choose_file(self,title):
        return filedialog.askopenfilename(parent=self.root,title=title,filetypes=[("显微图像","*.png *.tif *.tiff *.jpg *.jpeg"),("所有文件","*.*")])
    def choose_rgb_component(self,c,key,a):
        if np.array_equal(a[...,0],a[...,1]) and np.array_equal(a[...,1],a[...,2]):
            c[key+"_channel"]=0;return
        active=np.flatnonzero(np.any(a[...,:3]!=0,axis=(0,1)))
        if len(active)==1:
            c[key+"_channel"]=int(active[0]);return
        channel=simpledialog.askinteger(
            "RGB/RGBA 颜色分量",
            f"{key}：选择用于此分析通道的颜色分量\n0 = 红色，1 = 绿色，2 = 蓝色。Alpha 不参与分析。",
            parent=self.root,minvalue=0,maxvalue=2,
        )
        if channel is None:raise ValueError("未选择 RGB 颜色分量")
        c[key+"_channel"]=channel
    def source(self,c,key,path):
        c[key]=str(Path(path).resolve())
        if self.assay not in RGB or key!="image":
            suffix=Path(path).suffix.lower()
            if suffix in (".tif",".tiff"):
                import tifffile
                with tifffile.TiffFile(path) as t:
                    if len(t.series)!=1:raise ValueError("每个输入文件应只包含一个图像序列")
                    series=t.series[0]
                    if series.axes=="CYX":
                        n=series.shape[0]
                        channel=simpledialog.askinteger("通道选择",f"{key}：CYX 通道索引 (0–{n-1})",parent=self.root,minvalue=0,maxvalue=n-1)
                        if channel is None:raise ValueError("未选择通道")
                        c[key+"_channel"]=channel
                    elif series.axes=="YXS" and series.shape[-1] in (3,4):
                        self.choose_rgb_component(c,key,series.asarray())
            elif suffix in (".png",".jpg",".jpeg"):
                with Image.open(path) as im:
                    if im.mode in ("RGB","RGBA"):
                        self.choose_rgb_component(c,key,np.asarray(im))
    def add(self):
        def apply(rows):
            self.cases=rows;self.result_dir=None;self.output_map={};self.preview_dir=None;self._clear_analysis_results();self.refresh()
        open_manager(self.root,self.assay,self.config()["settings"],self.cases,self.source,apply)
    def selected(self):
        v=self.tree.selection();return int(v[0]) if v else None
    def remove(self):
        i=self.selected()
        if i is not None:self.cases.pop(i);self.result_dir=None;self.output_map={};self.preview_dir=None;self._clear_analysis_results();self.refresh()
    def refresh(self):
        self.invalidate_preview();self.last_preview_attempt=None
        self.tree.delete(*self.tree.get_children())
        for i,c in enumerate(self.cases):
            folder=self.output_map.get(i);status="已确认" if folder and (folder/"review/confirmation.json").is_file() else "已分析" if folder else "待分析"
            self.tree.insert("","end",iid=str(i),values=(c["group"],c["replicate"],c["field"],Path(c["image"]).name,status),tags=("even",) if i%2 else ())
        if self.cases:self.tree.selection_set("0")
        else:self.view.set("原图");self.preview_image=None;self.summary_text=None;self.render()
    def selected_changed(self):
        self.invalidate_preview();self.view.set("原图");self.zoom=1.;self.pan=[0.,0.];self.preview_image=None;self.primary_max=255.
        if not self.busy:self.safe(self.show_view)
        else:self.caption.configure(text="视野已切换 · 等待当前计算结束");self.render()
        self.schedule_preview()
    def import_bioslide(self,path=None):
        from .bioslide_receive import load_handoff,make_job,NATIVE,RGB as BRIDGE_RGB
        if self.busy:return
        if self.cases and not messagebox.askyesno("替换任务","请先保存现有任务。导入将替换样本列表，继续？",parent=self.root):return
        path=path or filedialog.askopenfilename(parent=self.root,title="选择BioSlide交接清单",filetypes=[("handoff.json","handoff.json"),("JSON","*.json")])
        if not path:return
        data=load_handoff(path,"quant-pro")
        choices=NATIVE if data["mode"]=="native-yx" else BRIDGE_RGB
        win=tk.Toplevel(self.root);win.title("BioSlide · 实验及样本映射");win.transient(self.root);win.grab_set()
        ttk.Label(win,text="选择实验、通道及生物学重复。导入不执行算法；阈值须在主界面校准。",wraplength=650).pack(padx=12,pady=8)
        assay=tk.StringVar(value="")
        box=ttk.Combobox(win,textvariable=assay,values=list(choices),state="readonly");box.pack(fill="x",padx=12)
        frame=ttk.Frame(win);frame.pack(fill="x",padx=12,pady=8)
        selectors=[]
        labels=[f"{c}: {name} ({dtype})" for c,name,dtype in data["channels"]]
        def rebuild(*args):
            for child in frame.winfo_children():child.destroy()
            selectors.clear()
            for role in choices.get(assay.get(),()):
                row=ttk.Frame(frame);row.pack(fill="x");ttk.Label(row,text=role,width=18).pack(side="left")
                field=ttk.Combobox(row,values=labels,state="readonly");field.pack(side="left",fill="x",expand=True);selectors.append(field)
        box.bind("<<ComboboxSelected>>",rebuild)
        ttk.Label(win,text=f"{len(data['fields'])} 个视野；单张扫描切片可包含多个视野。",wraplength=650).pack(padx=12)
        def accept():
            try:
                k=assay.get()
                if k not in choices or any(s.current()<0 for s in selectors):raise ValueError("请选择实验及全部通道角色")
                indices=[data["channels"][s.current()][0] for s in selectors]
                groups=[];reps=[]
                for f in data["fields"]:
                    g=simpledialog.askstring("分组",f"{f['label'] or f['uid']}: 确认实验组",initialvalue=f["group"],parent=win)
                    if g is None:return
                    r=simpledialog.askstring("生物学重复",f"{f['label'] or f['uid']}: 输入独立样本编号；同一动物/样本的多个视野使用同一编号",initialvalue=reps[-1] if reps else "",parent=win)
                    if r is None:return
                    groups.append(g.strip());reps.append(r.strip())
                settings=defaults(k)
                # Do not guess an isotropic scale from anisotropic/missing calibration.
                scale=data.get("pixel_size_xy_um")
                if "pixel_size_um" in settings and isinstance(scale,list) and len(scale)==2 and scale[0] is not None and scale[0]==scale[1]:
                    settings["pixel_size_um"]=scale[0]
                job=make_job(data,k,indices,groups,reps,settings)
                if not messagebox.askyesno("校准提示","载入的是待校准的任务。请在主界面检查阈值、算法和参数后再预览/运行。继续？",parent=win):return
                self.auto_preview.set(False);self.apply_job(job);win.destroy()
                self.status.set("BioSlide视野已载入 · 请校准参数 · 尚未分析")
            except Exception as exc:messagebox.showerror("导入失败",str(exc),parent=win)
        ttk.Button(win,text="确认映射并载入（不运行）",command=accept).pack(padx=12,pady=12)
        win.wait_window()

    def load(self):
        p=filedialog.askopenfilename(parent=self.root,filetypes=[("任务 JSON","*.json")])
        if not p:return
        self.apply_job(json.loads(Path(p).read_text(encoding="utf-8")))
    def apply_job(self,d):
        if d["schema"]!=1 or d["assay"] not in NAMES:raise ValueError("不支持的任务")
        self.parameter_lock=copy.deepcopy(d.get("parameter_lock"));self.recommendation=copy.deepcopy(d.get("initial_parameter_suggestion"));self.assay=d["assay"];self.cases=d["cases"];self.settings=d["settings"];self.result_dir=None;self.output_map={};self.preview_dir=None;self._clear_analysis_results()
        self.title.configure(text=NAMES[self.assay]);self.highlight();self.make_form();self.refresh()
    def save(self):
        d=self.config();p=filedialog.asksaveasfilename(parent=self.root,defaultextension=".json")
        if p:
            with Path(p).open("x",encoding="utf-8") as f:json.dump(d,f,ensure_ascii=False,indent=2)
    def load_result(self):
        path=filedialog.askdirectory(parent=self.root,title="选择含 job.json 的分析目录")
        if path:
            folder=Path(path)
            if (folder/"preview_log.json").exists():raise ValueError("临时预览不能载入为正式结果")
            self.apply_job(json.loads((folder/"job.json").read_text(encoding="utf-8")));self.bind_results(folder)
    def bind_results(self,folder):
        self.result_dir=Path(folder);self.result_preview_mode=False
        self.result_exported=not self._result_is_temporary(self.result_dir)
        self.output_map={i:self.result_dir/f"case_{i+1:05d}" for i in range(len(self.cases)) if (self.result_dir/f"case_{i+1:05d}"/"manifest.json").is_file()}
        self.refresh()
        self._show_analysis_results(self.result_dir,preview=False)
        self.center_tabs.select(self.results_tab)
    def _result_is_temporary(self,path):
        try:Path(path).resolve().relative_to(Path(self.tmp.name).resolve());return True
        except (ValueError,OSError):return False
    def _clear_analysis_results(self,message="运行单视野预览或批量分析后，在此检查指标与质量提示。"):
        if not hasattr(self,"analysis_results_tree"):return
        self.analysis_results_tree.delete(*self.analysis_results_tree.get_children())
        self.analysis_results_summary.set(message)
        self.export_analysis_button.state(["disabled"])
        self.ai_review_button.state(["disabled"])
        self.result_preview_mode=False
    def _show_analysis_results(self,folder,preview=False):
        folder=Path(folder)
        self.analysis_results_tree.delete(*self.analysis_results_tree.get_children())
        case_dirs=[folder] if (folder/"manifest.json").is_file() else sorted(folder.glob("case_*"))
        loaded=0
        for case_dir in case_dirs:
            manifest_path=case_dir/"manifest.json"
            if not manifest_path.is_file():continue
            try:record=json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError,json.JSONDecodeError):continue
            loaded+=1;identity=(record.get("group",""),record.get("replicate",""),record.get("field",""))
            for key,value in sorted(record.get("metrics",{}).items()):
                if value is None:value_text="—"
                elif isinstance(value,bool):value_text="是" if value else "否"
                elif isinstance(value,(int,float)):value_text=f"{value:.6g}" if isinstance(value,float) else str(value)
                else:continue
                self.analysis_results_tree.insert("","end",values=(*identity,key,value_text))
            for warning in record.get("warnings",[]):
                self.analysis_results_tree.insert("","end",values=(*identity,"复核提示",warning),tags=("warning",))
        self.analysis_results_tree.tag_configure("warning",background="#fff4db",foreground="#77520b")
        log_path=folder/"batch_log.json"
        log={}
        if log_path.is_file():
            try:log=json.loads(log_path.read_text(encoding="utf-8"))
            except (OSError,json.JSONDecodeError):pass
        for failure in log.get("failures",[]):
            self.analysis_results_tree.insert("","end",values=(failure.get("group",""),failure.get("replicate",""),failure.get("field",""),"分析失败",failure.get("error","未知错误")),tags=("warning",))
        self.result_preview_mode=preview
        if preview:
            self.analysis_results_summary.set(f"单视野预览候选结果 · 已读取 {loaded} 个视野 · 仅供检查，不能导出为正式结果。请同时检查上方分割叠加图和提示。")
            self.export_analysis_button.state(["disabled"])
            self.ai_review_button.state(["disabled"])
        else:
            expected=log.get("expected",loaded);success=log.get("successful",loaded);failures=len(log.get("failures",[]))
            reviewed="已复核批次" if log.get("reviewed") else "待人工核查的候选结果"
            self.analysis_results_summary.set(f"{reviewed} · 成功 {success}/{expected} · 失败 {failures} · 表格包含逐视野指标与质量提示；确认后再导出。")
            if (folder/"results.xlsx").is_file():self.export_analysis_button.state(["!disabled"])
            else:self.export_analysis_button.state(["disabled"])
            if self.output_map and any(any((case_dir/name).is_file() for name in ("overlay.png","marker_merge_overlay.png","stained_area_overlay.png")) for case_dir in self.output_map.values()):
                self.ai_review_button.state(["!disabled"])
            else:self.ai_review_button.state(["disabled"])
    def export_analysis_results(self):
        if self.result_preview_mode or not self.result_dir or not (Path(self.result_dir)/"results.xlsx").is_file():
            raise ValueError("请先完成批量分析；单视野预览不能导出为正式结果")
        destination=filedialog.askdirectory(parent=self.root,title="选择已核查分析结果的导出位置")
        if not destination:return
        source=Path(self.result_dir).resolve();target=Path(destination).resolve()/source.name
        if source==target:
            self.result_exported=True;self.status.set("分析结果已在所选目录中，无需复制");return
        if target.exists():raise FileExistsError(f"目标目录已存在，未覆盖任何文件：{target}")
        shutil.copytree(source,target)
        self.result_exported=True;self.status.set("已导出完整分析结果目录："+str(target))
        messagebox.showinfo("导出完成",f"已导出分析结果及复核材料：\n{target}",parent=self.root)
    def open_ai_result_review(self):
        if self.ai_review_busy or self.siwc_login_busy:raise ValueError("ChatGPT operation is already running")
        if self.result_preview_mode or not self.result_dir or not self.output_map:raise ValueError("请先完成批量分析；单视野临时预览不能提交复核")
        from . import siwc_chatgpt
        from .codex_result_review import MAX_FIELDS
        candidates=[]
        for i,folder in sorted(self.output_map.items()):
            manifest_path=folder/"manifest.json"
            if not manifest_path.is_file():continue
            overlay=next((folder/name for name in ("marker_merge_overlay.png","overlay.png","stained_area_overlay.png","compartment_overlay.png") if (folder/name).is_file()),None)
            if overlay is None:continue
            try:record=json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError,json.JSONDecodeError):continue
            if i>=len(self.cases):continue
            case=self.cases[i]
            local_id=f'{case.get("group","")} / {case.get("replicate","")} / {case.get("field","")} · {Path(case["image"]).name}'
            metrics=record.get("metrics",{})
            metric_text=" · ".join(f"{k}={v}" for k,v in metrics.items() if k in ("candidate_nucleus_count","valid_nc_ratio_count","mean_nc_ratio","object_count","candidate_cell_count") and v is not None)
            candidates.append({"folder":folder,"manifest_path":manifest_path,"manifest_sha256":hashlib.sha256(manifest_path.read_bytes()).hexdigest(),"overlay":overlay,"record":record,"local_id":local_id,"metric_text":metric_text})
        if not candidates:raise ValueError("结果目录中没有可复核的叠加预览")
        win=tk.Toplevel(self.root);win.title("选择交给 ChatGPT 复核的视野");win.geometry("740x540");win.transient(self.root)
        ttk.Label(win,text="选择需要复核的视野（每次最多 6 个）",style="Title.TLabel",padding=12).pack(anchor="w")
        ttk.Label(win,text="通过官方 Sign in with ChatGPT 授权后，软件会把所选叠加预览和脱敏指标发送到 Responses API；不会发送原始 TIFF、文件路径、组名或重复编号。叠加图像素仍可能包含图中烧录的身份信息。",wraplength=700,padding=(12,4)).pack(anchor="w")
        listing=tk.Listbox(win,selectmode="extended",exportselection=False,height=11);listing.pack(fill="both",expand=True,padx=12,pady=8)
        for item in candidates:listing.insert("end",item["local_id"]+(" · "+item["metric_text"] if item["metric_text"] else ""))
        for index in range(min(MAX_FIELDS,len(candidates))):listing.selection_set(index)
        actions=ttk.Frame(win,padding=10);actions.pack(fill="x")
        try:connected=siwc_chatgpt.accounts()
        except Exception as exc:connected=[];init_error=str(exc)
        else:init_error=""
        def display(row):return f'{row.get("email") or row.get("subject_hint") or "ChatGPT account"} · {row["client_id"][-8:]}'
        choices={display(row):row["client_id"] for row in connected}
        active=next((row for row in connected if row.get("active")),None)
        account_choice=tk.StringVar(value=display(active) if active else "")
        account_box=ttk.Combobox(actions,textvariable=account_choice,values=list(choices),state="readonly",width=30)
        account_box.pack(side="left",padx=(0,8))
        status=tk.StringVar(value=("系统安全凭据库不可用："+init_error) if init_error else ("已连接 ChatGPT："+display(active) if active else "尚未连接 ChatGPT；点击登录后将在系统浏览器中完成 OAuth 授权。"))
        ttk.Label(win,textvariable=status,wraplength=700,padding=(12,0,12,8)).pack(anchor="w")
        def select_account(_event=None):
            client_id=choices.get(account_choice.get())
            if client_id:
                siwc_chatgpt.select_account(client_id);status.set("当前 ChatGPT 账号："+account_choice.get())
        account_box.bind("<<ComboboxSelected>>",select_account)
        login_state={"window":win,"status":status,"box":account_box,"choice":account_choice,"choices":choices}
        def launch_login(add_account=False):
            if self.siwc_login_busy:return
            selected=choices.get(account_choice.get())
            client_id=None if add_account or not selected else selected
            self.siwc_login_busy=True
            status.set("正在打开系统浏览器；请在 OpenAI 页面完成 ChatGPT 账号和套餐授权…")
            def worker():
                try:
                    account=siwc_chatgpt.sign_in(client_id)
                    self.events.put(("siwc_signin",(account,None,login_state)))
                except Exception as exc:self.events.put(("siwc_signin",(None,str(exc),login_state)))
            threading.Thread(target=worker,daemon=True).start()
        def start_review():
            selected=list(listing.curselection())
            if not selected:messagebox.showerror("选择视野","至少选择一个视野。",parent=win);return
            if len(selected)>MAX_FIELDS:messagebox.showerror("选择视野",f"每次最多选择 {MAX_FIELDS} 个视野。",parent=win);return
            try:
                select_account()
                if siwc_chatgpt.active_account() is None:raise ValueError("请先使用 Continue with ChatGPT 完成官方账号授权。")
            except Exception as exc:messagebox.showerror("ChatGPT 账号",str(exc),parent=win);return
            consent=("将通过官方 Sign in with ChatGPT 授权的账号和 OpenAI Responses API，把所选叠加预览、实验类型、数值指标、方法说明和质量警告发送给 ChatGPT。\n\n"
                     "不会发送原始 TIFF、文件路径、组名、重复编号或任务 JSON。PNG 本身包含图像像素，图中烧录的标签仍可能暴露身份信息。意见只作质量复核，不会改变定量结果。\n\n继续发送？")
            if not messagebox.askyesno("授权 ChatGPT 复核",consent,parent=win):return
            win.destroy();self.ai_review_busy=True;self.ai_review_button.state(["disabled"])
            report_win=tk.Toplevel(self.root);report_win.title("ChatGPT 分析结果复核");report_win.geometry("760x560");report_win.transient(self.root)
            text=tk.Text(report_win,wrap="word",height=25);text.pack(fill="both",expand=True,padx=12,pady=12)
            text.insert("1.0","正在使用已授权的 ChatGPT 账号检查所选预览…\n此意见不会修改分析结果。")
            text.configure(state="disabled");self.ai_review_window=report_win
            save_button=ttk.Button(report_win,text="另存复核意见",state="disabled");save_button.pack(anchor="e",padx=12,pady=(0,12));save_button.configure(command=self.save_ai_result_review)
            payload=[];snapshot=[]
            for index in selected:
                item=candidates[index];record=item["record"];effective=record.get("effective",{})
                safe_parameters={key:effective[key] for key in ("nuclear_threshold_raw","cell_threshold_raw","cell_threshold","min_area","seed_distance","compartment_source","cytoplasm_inner_distance_px","cytoplasm_outer_distance_px") if key in effective}
                payload.append({"metrics":record.get("metrics",{}),"warnings":record.get("warnings",[]),"method":json.dumps({"algorithm":record.get("algorithm",""),"parameters":safe_parameters},ensure_ascii=False),"overlay":item["overlay"]})
                snapshot.append({"id":item["local_id"],"manifest_path":item["manifest_path"],"manifest_sha256":item["manifest_sha256"]})
            assay=self.assay
            def review_worker():
                try:
                    from .codex_result_review import review
                    result=review(assay,payload,consent=True)
                    self.events.put(("ai_result_review",(result,None,snapshot,assay)))
                except Exception as exc:self.events.put(("ai_result_review",(None,str(exc),snapshot,assay)))
            threading.Thread(target=review_worker,daemon=True).start()
        ttk.Button(actions,text="Continue with ChatGPT",command=lambda:launch_login(False)).pack(side="left",padx=(0,6))
        ttk.Button(actions,text="添加/切换账号",command=lambda:launch_login(True)).pack(side="left",padx=(0,6))
        ttk.Button(actions,text="发送并复核",command=start_review,style="Accent.TButton").pack(side="right")

    def _format_ai_result_review(self,report):
        severity={"critical":"严重问题","warning":"需要检查","info":"提示"}
        lines=["ChatGPT 复核意见（仅供参考，不是准确性认证）","",report.get("summary","")]
        for i,item in enumerate(report.get("findings",[]),1):
            lines.extend(["",f'{i}. 视野 {item["field"]} · {severity.get(item["severity"],item["severity"])}',"观察："+item["issue"],"依据："+item["evidence"],"建议人工检查："+item["manual_check"]])
        for title,key in (("跨视野观察","cross_field_notes"),("限制","limitations")):
            values=report.get(key,[])
            if values:lines.extend(["",title,*["• "+v for v in values]])
        return "\n".join(lines)
    def finish_ai_result_review(self,report,error,local_snapshot,assay):
        self.ai_review_busy=False
        if self.ai_review_button.winfo_exists():self.ai_review_button.state(["!disabled"])
        win=self.ai_review_window
        if not win or not win.winfo_exists():return
        text=next((w for w in win.winfo_children() if isinstance(w,tk.Text)),None)
        if error:
            self.status.set("ChatGPT 复核失败："+error)
            if text and text.winfo_exists():text.configure(state="normal");text.delete("1.0","end");text.insert("1.0","复核失败："+error);text.configure(state="disabled")
            return
        for item in local_snapshot:
            try:current=hashlib.sha256(Path(item["manifest_path"]).read_bytes()).hexdigest()
            except OSError:current=""
            if current!=item["manifest_sha256"]:
                self.status.set("复核已丢弃：分析结果在请求期间发生变化，请重新提交")
                if text and text.winfo_exists():text.configure(state="normal");text.delete("1.0","end");text.insert("1.0","所选分析结果在复核期间发生变化，意见未关联到当前结果。请重新运行复核。");text.configure(state="disabled")
                return
        self.last_ai_review_doc={"schema":1,"utc":datetime.now().astimezone().isoformat(),"assay":assay,"provider":"OpenAI Responses API via Sign in with ChatGPT","scope":"Selected downscaled overlay previews, sanitized metrics, methods and warnings; no source paths or group/replicate identifiers were sent.","fields":[{"id":x["id"],"manifest_sha256":x["manifest_sha256"]} for x in local_snapshot],"review":report,"limitations":["Model opinion is advisory and may be wrong.","It does not change, validate or approve quantitative results."]}
        if text and text.winfo_exists():text.configure(state="normal");text.delete("1.0","end");text.insert("1.0",self._format_ai_result_review(report));text.configure(state="disabled")
        for button in win.winfo_children():
            if isinstance(button,ttk.Button) and button.cget("text")=="另存复核意见":button.state(["!disabled"])
        self.status.set("ChatGPT 复核完成 · 仅供参考 · 定量结果未更改")
    def save_ai_result_review(self):
        if not self.last_ai_review_doc:raise ValueError("当前没有可保存的 ChatGPT 复核意见")
        path=filedialog.asksaveasfilename(parent=self.ai_review_window,title="另存 ChatGPT 复核意见",defaultextension=".json",filetypes=[("JSON","*.json")])
        if not path:return
        with Path(path).open("x",encoding="utf-8") as stream:json.dump(self.last_ai_review_doc,stream,ensure_ascii=False,indent=2,allow_nan=False)
        self.status.set("已另存 ChatGPT 复核意见（与原分析结果分开）："+path)
    def original_display(self,c):
        def load(path,channel,rgb):return load_rgb_local(path) if rgb else load_plane(path,channel)
        return self.display_cache.get(c["image"],c.get("image_channel"),self.assay in RGB,load)
    def show_view(self):
        i=self.selected()
        if i is None:return
        c=self.cases[i];folder=self.preview_dir if self.preview_index==i and self.preview_dir else self.output_map.get(i)
        self.clear_object_selection();self.display_folder=folder
        mode=self.view.get()
        scope="局部临时预览（正式ROI不变）" if folder and folder==self.preview_dir and self.preview_signature is None else "临时预览" if folder and folder==self.preview_dir else "历史批次"
        if mode=="原图":
            self.preview_image,meta=self.original_display(c)
            self.primary_max=meta["maximum"];self.sync_slider()
            self.caption.configure(text=f"{Path(c['image']).name} · {meta['shape'][1]} × {meta['shape'][0]} · {meta['dtype']}")
        elif not folder:
            self.view.set("原图");raise ValueError("请先预览分割或运行分析")
        elif mode=="结果摘要":
            m=json.loads((folder/"manifest.json").read_text(encoding="utf-8"));self.preview_image=None
            self.summary_text="\n".join(f"{k}: {v}" for k,v in list(m["metrics"].items())[:12])+"\n"+"\n".join(m.get("warnings",[])[:3])
            self.caption.configure(text=scope+" · 结果摘要及警告；正式分析才生成Excel");self.render();return
        elif mode=="双图对照":
            raw,_=self.original_display(c)
            with Image.open(folder/"overlay.png") as im:overlay=im.copy()
            self.preview_image=compare_images(raw,overlay)
            self.caption.configure(text="左：原图  |  右：分割叠加  ·  "+scope)
        elif mode=="二值掩膜":
            import tifffile
            mask=tifffile.imread(folder/"labels.tif")>0
            self.preview_image=Image.fromarray(mask.astype(np.uint8)*255).convert("RGB")
            self.caption.configure(text="主输出二值掩膜 · 白色为候选前景 · "+scope)
        else:
            p=folder/"overlay.png"
            if mode=="骨架 / 合并":
                p=next((folder/n for n in ("soma_skeleton_overlay.png","skeleton_overlay.png","cell_marker_overlay.png","marker_merge_overlay.png") if (folder/n).is_file()),p)
            with Image.open(p) as im:self.preview_image=im.copy()
            self.caption.configure(text=scope+" · 显示增强不改变定量原始像素")
        self.render()
    def render(self):
        self.canvas.delete("all")
        if self.view.get()=="结果摘要" and self.preview_image is None and self.summary_text:
            self.canvas.create_text(16,16,anchor="nw",fill="white",width=max(100,self.canvas.winfo_width()-32),text=self.summary_text);return
        if self.preview_image is None:
            self.canvas.create_text(max(1,self.canvas.winfo_width())/2,max(1,self.canvas.winfo_height())/2,text="添加图片 · 开始分析",fill="#b5c8d8",font=("Microsoft YaHei UI",14));return
        im=self.preview_image
        cw,ch=max(1,self.canvas.winfo_width()),max(1,self.canvas.winfo_height())
        # Resample only the visible source rectangle, never allocate a huge zoomed image.
        scale=min(max(1,cw-12)/im.width,max(1,ch-12)/im.height)*self.zoom
        x=cw/2+self.pan[0]-im.width*scale/2;y=ch/2+self.pan[1]-im.height*scale/2
        left,top=max(0.,-x/scale),max(0.,-y/scale)
        right,bottom=min(im.width,(cw-x)/scale),min(im.height,(ch-y)/scale)
        if right<=left or bottom<=top:return
        dw=max(1,round((right-left)*scale));dh=max(1,round((bottom-top)*scale))
        visible=im.resize((dw,dh),Image.Resampling.NEAREST if self.zoom>1 else Image.Resampling.BILINEAR,box=(left,top,right,bottom))
        self.photo=ImageTk.PhotoImage(visible);self.canvas.create_image(x+left*scale,y+top*scale,image=self.photo,anchor="nw")
        if self.object_hit is not None and self.object_cache is not None:
            from .object_inspector import display_bbox
            rect=display_bbox(self.object_hit["bbox"],im.size,self.object_cache["labels"].shape,self.view.get()=="双图对照")
            self.canvas.create_rectangle(x+rect[0]*scale,y+rect[1]*scale,x+rect[2]*scale,y+rect[3]*scale,outline="#ffd36a",width=2,dash=(4,2))
    def fit(self):
        self.zoom=1.;self.pan=[0.,0.];self.render()
    def change_zoom(self,factor):
        self.zoom=max(1.,min(16.,self.zoom*factor))
        if self.zoom==1:self.pan=[0.,0.]
        self.render()
    def clear_object_selection(self):
        self.object_cache=None;self.object_hit=None
        if self.object_window is not None:
            try:self.object_window.destroy()
            except tk.TclError:pass
            self.object_window=None
    def pan_start(self,event):
        self.drag=(event.x,event.y);self.click_origin=self.drag;self.click_moved=False
    def pan_move(self,event):
        if self.click_origin and (abs(event.x-self.click_origin[0])+abs(event.y-self.click_origin[1])>4):self.click_moved=True
        if self.drag and self.zoom>1:
            self.pan[0]+=event.x-self.drag[0];self.pan[1]+=event.y-self.drag[1]
            self.drag=(event.x,event.y);self.render()
    def pan_end(self,event):
        moved=self.click_moved;self.drag=None;self.click_origin=None
        if not moved and not self.busy:self.safe(lambda:self.inspect_object(event.x,event.y))
    def inspect_object(self,cx,cy):
        from .object_inspector import load_index,query,image_point,table_spec
        mode=self.view.get();folder=self.display_folder;im=self.preview_image
        if self.assay=="coloc":
            if mode!="骨架 / 合并" or not folder or not (folder/"cell_marker_overlay.png").exists():return
        elif mode not in ("分割叠加","二值掩膜","双图对照") or not table_spec(self.assay):return
        if folder is None or im is None:return
        cw,ch=max(1,self.canvas.winfo_width()),max(1,self.canvas.winfo_height())
        scale=min(max(1,cw-12)/im.width,max(1,ch-12)/im.height)*self.zoom
        x=cw/2+self.pan[0]-im.width*scale/2;y=ch/2+self.pan[1]-im.height*scale/2
        px,py=(cx-x)/scale,(cy-y)/scale
        if not 0<=px<im.width or not 0<=py<im.height:return
        if self.object_cache is None:self.object_cache=load_index(folder)
        point=image_point(px,py,im.size,self.object_cache["labels"].shape,mode=="双图对照")
        if point is None:return
        hit=query(self.object_cache,*point);self.object_hit=hit
        if hit is None:
            if self.object_window is not None:
                self.object_window.destroy();self.object_window=None
            self.status.set("当前像素为背景 · 未选中候选对象");self.render();return
        self.render();self.show_object_details(hit)
    def show_object_details(self,hit):
        if self.object_window is None or not self.object_window.winfo_exists():
            self.object_window=tk.Toplevel(self.root);self.object_window.geometry("450x530");self.object_window.transient(self.root)
        win=self.object_window
        for w in win.winfo_children():w.destroy()
        win.title("对象定量明细 · "+str(hit["id"]))
        scope="临时预览" if self.object_cache["preview"] else "已人工复核结果" if self.object_cache["reviewed"] else "未复核正式分析"
        ttk.Label(win,text=hit["kind"]+" #"+str(hit["id"])+" · "+scope,style="Section.TLabel",padding=10).pack(anchor="w")
        ttk.Label(win,text="原始像素坐标："+str(hit["click"])+"；黄色框为对象外接矩形。",wraplength=410,padding=8).pack(anchor="w")
        body=ttk.Frame(win,padding=8);body.pack(fill="both",expand=True)
        tree=ttk.Treeview(body,columns=("key","value"),show="headings");tree.heading("key",text="指标");tree.heading("value",text="测量值")
        tree.column("key",width=260,stretch=True);tree.column("value",width=130,stretch=True)
        sc=ttk.Scrollbar(body,orient="vertical",command=tree.yview);tree.configure(yscrollcommand=sc.set);sc.pack(side="right",fill="y");tree.pack(side="left",fill="both",expand=True)
        names={"label":"对象编号","cell_label":"细胞编号","area_px2":"面积 (px²)","area_um2":"面积 (μm²)","mfi_raw":"原始平均荧光强度","ctcf":"背景校正积分荧光","classification":"分类","assigned_cell_label":"归属细胞编号","touches_invalid_boundary":"接触有效区域边界","skeleton_length_px":"骨架长度 (px)","skeleton_length_um":"骨架长度 (μm)"}
        for k,v in hit["row"].items():
            if v is None or v=="":value="—"
            elif isinstance(v,float):value=f"{v:.6g}"
            else:value=str(v)
            tree.insert("","end",values=(names.get(k,k),value))
        ttk.Label(win,text="仅展示该实例已计算的指标；不是新的生物学分类或准确性认证。",wraplength=410,padding=8).pack(anchor="w")
        def close():
            self.object_hit=None;self.object_window=None;win.destroy();self.render()
        win.protocol("WM_DELETE_WINDOW",close)
        self.status.set("已选中 "+hit["kind"]+" #"+str(hit["id"])+" · "+scope)

    def cancel_batch(self):
        if self.busy and self.cancel_event is not None:
            self.cancel_event.set();self.cancel_button.state(["disabled"]);self.status.set("已请求停止 · 当前视野完成后保存部分结果")
    def start(self,d,out,kind,review_root=None):
        custom=d["settings"].get("source_plugin") is not None
        if custom:
            from .source_registry import for_job
            entry=for_job(d["assay"],d["settings"])
            if not messagebox.askyesno("自定义源码引擎","使用本地已审核候选："+entry["name"]+"。将在可信Docker容器执行候选代码，不调用外部AI。仅在隔离测试环境使用；是否继续？",parent=self.root):return
        if d["settings"].get("pair_sources") is not None:
            from .pair_sources import resolve_sources
            entries=resolve_sources(d["settings"],d["assay"])
            if not messagebox.askyesno("双通道自定义算法","分别使用 "+entries["a"]["name"]+" / "+entries["b"]["name"]+"，在可信 Docker 中运行，不调用AI；须另行验证配对准确性。继续？",parent=self.root):return
            custom=True
        self.cancel_preview_timer();self.running_kind=kind
        self.cancel_event=threading.Event() if kind in ("batch","reviewed") else None
        event=self.cancel_event
        if event is not None:self.cancel_button.state(["!disabled"])
        self.busy=True;self.progress.set(0);self.status.set("正在全分辨率预览…" if kind in ("preview","local_preview") else "正在 CPU 分析…")
        if kind in ("preview","local_preview"):
            self.running_preview_signature=json.dumps(d,sort_keys=True,allow_nan=False)
            self.last_preview_attempt=self.running_preview_signature
            self.invalidate_preview()
        self.running_signature=json.dumps(d["settings"],sort_keys=True,allow_nan=False)
        for b in self.work_buttons:b.state(["disabled"])
        def worker():
            try:
                r,f=run_job(d,out,lambda i,n:self.events.put(("progress",100*i/n)),review_root=review_root,allow_custom_source=custom,preview_only=kind in ("preview","local_preview"),cancelled=event.is_set if event is not None else None)
                self.events.put(("done",(kind,out,len(r),len(f))))
            except Exception as e:self.events.put(("error",str(e)))
        threading.Thread(target=worker,daemon=True).start()
    def recommend_parameters(self):
        if self.busy:return
        d=self.selected_job()
        if not d:raise ValueError("请选择具有代表性的校准视野")
        from .parameter_suggest import recommend,SUPPORTED
        if d["assay"] not in SUPPORTED:raise ValueError("该实验需使用现有预设或阴性对照确定阳性阈值，暂不自动推荐。")
        if not messagebox.askyesno("初始参数建议","使用当前代表性校准视野生成初始分割阈值，并应用到本批统一参数？\n不调整生物学阳性阈值、尺度、面积过滤或其他规则。请检查预览。",parent=self.root):return
        self.cancel_preview_timer();self.busy=True;self.running_kind="recommendation"
        self.recommendation_signature=self.current_preview_signature()
        self.status.set("正在读取原始强度并计算初始建议…");self.progress.set(0)
        for btn in self.work_buttons:btn.state(["disabled"])
        def worker():
            try:self.events.put(("recommendation",recommend(d)))
            except Exception as e:self.events.put(("error",str(e)))
        threading.Thread(target=worker,daemon=True).start()
    def preview(self,automatic=False):
        if self.busy:return
        i=self.selected()
        if i is None:raise ValueError("请选择样本")
        d=self.selected_job()
        if automatic and (d["settings"].get("source_plugin") is not None or d["settings"].get("pair_sources") is not None):return
        sig=json.dumps(d,sort_keys=True,allow_nan=False)
        if automatic and sig in (self.preview_signature,self.last_preview_attempt):return
        self.cancel_preview_timer()
        out=Path(self.tmp.name)/datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        self.pending_preview_index=i;self.pending_preview_output=out
        self.start(d,out,"preview")
    def current_preview_valid(self):
        if not self.preview_dir or self.preview_signature!=self.current_preview_signature():return False
        try:
            m=json.loads((self.preview_dir/"manifest.json").read_text(encoding="utf-8"))
            for src in m["sources"].values():
                h=hashlib.sha256()
                with Path(src["path"]).open("rb") as f:
                    for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
                if h.hexdigest()!=src["sha256"]:return False
            return True
        except Exception:return False
    def run(self):
        d=self.config()
        if not d["cases"]:raise ValueError("请添加样本")
        from .batch_calibration import preflight
        check=preflight(d)
        self.cancel_preview_timer()
        checked=self.current_preview_valid()
        msg=("当前视野的预览与参数一致。请确认已检查代表性对照视野的分割、掩膜和警告。"
             if checked else "当前视野没有与最新参数及文件一致的有效预览。建议先预览并检查代表性对照视野。仍要跳过预览直接分析？")
        if check["locked"]:msg="代表性视野已确认锁定，校准文件及任务一致。"+msg
        if not messagebox.askyesno("确认批量分析",msg+"\n\n将统一参数应用于 "+str(len(d["cases"]))+" 个视野，不按分组自动调参。",parent=self.root):
            self.schedule_preview();return
        if self.result_dir and self._result_is_temporary(self.result_dir) and not self.result_exported:
            if not messagebox.askyesno("替换待核查结果","上一次分析结果尚未导出。继续会清除该临时结果。是否继续？",parent=self.root):return
            shutil.rmtree(self.result_dir,ignore_errors=True)
        out=Path(self.tmp.name)/datetime.now().strftime("analysis_%Y%m%d_%H%M%S_%f")
        self.start(d,out,"batch")
    def unlock_parameters(self):
        if self.parameter_lock is None:self.status.set("当前无参数锁定");return
        if messagebox.askyesno("解除锁定","解除校准参数锁定？原有批次及记录不变。",parent=self.root):
            self.parameter_lock=None;self.status.set("已解除锁定 · 建议修改后重新多图校准")
    def export_preset(self):
        from .batch_calibration import preset
        name=simpledialog.askstring("实验参数预设","输入预设名称（建议包含染色、倍率、版本）",parent=self.root)
        if not name:return
        d=self.config();data=preset(d["assay"],d["settings"],name)
        p=filedialog.asksaveasfilename(parent=self.root,defaultextension=".json",filetypes=[("参数预设","*.json")])
        if p:
            from .workspace import write_json
            write_json(p,data);self.status.set("已保存独立参数预设 · 不包含样本文件或校准锁")
    def import_preset(self):
        from .batch_calibration import load_preset
        p=filedialog.askopenfilename(parent=self.root,filetypes=[("参数预设","*.json")])
        if not p:return
        settings=load_preset(p,self.assay)
        if not messagebox.askyesno("应用参数预设","替换当前参数并解除原校准锁？请使用新实验的代表性视野重新预览。",parent=self.root):return
        self.parameter_lock=None;self.recommendation=None;self.settings=settings;self.make_form();self.parameters_changed()
    def open_calibration(self):
        if self.busy:return
        d=self.config()
        if len(d["cases"])<2:raise ValueError("至少添加两张代表性图像")
        win=tk.Toplevel(self.root);win.title("多图联合校准");win.geometry("620x460");win.transient(self.root);win.grab_set()
        ttk.Label(win,text="选择2–6张代表性校准图（建议含不同独立重复及对照）。所有图使用同一套参数。",wraplength=570,padding=12).pack(anchor="w")
        lb=tk.Listbox(win,selectmode="extended",exportselection=False);lb.pack(fill="both",expand=True,padx=12,pady=6)
        for i,c in enumerate(d["cases"]):lb.insert("end",f'{i+1} · {c["group"]} / {c["replicate"]} / {c["field"]} · {Path(c["image"]).name}')
        def start():
            ids=list(lb.curselection())
            if not 2<=len(ids)<=6:messagebox.showerror("校准","请选择2–6张图",parent=win);return
            win.destroy();self.safe(lambda:self.start_calibration(d,ids))
        ttk.Button(win,text="统一参数预览",command=start).pack(pady=10)
    def start_calibration(self,d,ids):
        from .batch_calibration import calibrate,job_identity
        if self.busy or job_identity(self.config())!=job_identity(d):raise ValueError("任务已变化")
        self.cancel_preview_timer();self.busy=True;self.running_kind="calibration"
        self.status.set("多图统一参数预览中…");self.progress.set(0)
        for b in self.work_buttons:b.state(["disabled"])
        out=Path(self.tmp.name)/datetime.now().strftime("calibration_%Y%m%d_%H%M%S_%f")
        def worker():
            try:self.events.put(("calibration",(out,calibrate(d,ids,out,lambda i,n:self.events.put(("progress",100*i/n))))))
            except Exception as exc:
                shutil.rmtree(out,ignore_errors=True);self.events.put(("error",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def show_calibration(self,out,report):
        from .batch_calibration import confirm,job_identity
        if self.calibration_output and self.calibration_output!=out:shutil.rmtree(self.calibration_output,ignore_errors=True)
        self.calibration_output=out
        if job_identity(self.config())!=report["job_identity"]:
            self.status.set("任务已改变 · 校准结果已过期");return
        win=tk.Toplevel(self.root);win.title("联合校准结果 · 逐图检查");win.geometry("1000x670");win.transient(self.root);win.grab_set()
        left=ttk.Frame(win,padding=10);left.pack(side="left",fill="y")
        right=ttk.Frame(win,padding=10);right.pack(side="left",fill="both",expand=True)
        lb=tk.Listbox(left,width=28,height=9,exportselection=False);lb.pack(fill="x")
        details=tk.Text(left,width=36,height=18,wrap="word");details.pack(fill="both",expand=True)
        image=ttk.Label(right);image.pack(fill="both",expand=True)
        seen=set()
        for row in report["fields"]:lb.insert("end",f'{row["group"]}/{row["replicate"]}/{row["field"]} · {row["status"]}')
        def show(ev=None):
            ids=lb.curselection()
            if not ids:return
            i=int(ids[0]);row=report["fields"][i];seen.add(i)
            details.delete("1.0","end");details.insert("1.0",json.dumps({k:row.get(k) for k in ("metrics","warnings","qc","error") if k in row},ensure_ascii=False,indent=2))
            if row["status"]=="computed":
                with Image.open(row["overlay"]) as im:pic=im.copy()
                pic.thumbnail((680,580));image.photo=ImageTk.PhotoImage(pic);image.configure(image=image.photo,text="")
            else:image.configure(image="",text="此视野计算失败")
        def lock():
            try:
                if len(seen)!=len(report["fields"]):raise ValueError("请逐张查看所有校准视野")
                if not messagebox.askyesno("确认锁定","确认已检查全部代表性视野及警告？此操作仅锁定统一参数，并非准确率验收。",parent=win):return
                self.parameter_lock=confirm(self.config(),report);self.status.set("多图校准已确认 · 参数与样本锁定");win.destroy()
            except Exception as e:messagebox.showerror("锁定失败",str(e),parent=win)
        ttk.Button(left,text="确认并锁定参数",command=lock,state="normal" if report["complete"] else "disabled").pack(fill="x",pady=6)
        lb.bind("<<ListboxSelect>>",show);lb.selection_set(0);show()
    def review(self):
        i=self.selected()
        if self.assay in NO_REVIEW:raise ValueError("该模式须通过修改参数或输入掩膜重新分析")
        folder=self.output_map.get(i)
        if not folder:raise ValueError("请先运行批量分析；临时预览不能作为复核记录")
        open_editor(self.root,folder)
    def consolidate(self):
        if not self.result_dir:raise ValueError("请先运行或载入自动分析结果")
        d=json.loads((self.result_dir/"job.json").read_text(encoding="utf-8"))
        out=Path(self.tmp.name)/datetime.now().strftime("reviewed_%Y%m%d_%H%M%S_%f")
        self.start(d,out,"reviewed",self.result_dir)
    def local_preview(self):
        d=self.selected_job()
        if not d:raise ValueError("请选择样本")
        if self.assay not in ("transwell","colony","bodipy","mitochondria","puncta","microglia"):
            raise ValueError("局部预览暂支持单通道分割及结晶紫实验")
        s=d["settings"];c=d["cases"][0]
        if any(s.get(k) is not None for k in ("source_plugin","pair_sources")) or any(c.get(k) for k in ("cells","soma","cell_reuse")) or s.get("plated_cells") is not None:
            raise ValueError("注册算法、外部细胞标签及全孔接种效率需使用正式ROI预览")
        a,_=load_rgb_local(c["image"]) if self.assay in RGB else load_plane(c["image"],c.get("image_channel"))
        image=Image.fromarray(a if a.ndim==3 else visualize(a,np.zeros(a.shape,np.int32)))
        original=self.current_preview_signature();idx=self.selected()
        from .roi_ui import open_roi
        def apply(box):
            if not box:raise ValueError("请框选局部区域")
            if self.busy or self.current_preview_signature()!=original:raise ValueError("当前任务已变化")
            current=c.get("roi",s.get("roi"))
            if current:
                box=[max(box[0],current[0]),max(box[1],current[1]),min(box[2],current[2]),min(box[3],current[3])]
                if box[0]>=box[2] or box[1]>=box[3]:raise ValueError("局部区域与正式ROI无交集")
            c["roi"]=box
            d.pop("initial_parameter_suggestion",None)
            self.auto_preview.set(False);self.cancel_preview_timer()
            out=Path(self.tmp.name)/datetime.now().strftime("%Y%m%d_%H%M%S_%f")
            self.pending_preview_index=idx;self.pending_preview_output=out
            self.local_base_signature=original
            self.start(d,out,"local_preview")
        open_roi(self.root,image,c.get("roi",s.get("roi")),apply)
    def open_channel_inspector(self):
        d=self.selected_job()
        if not d:raise ValueError("请选择多通道样本")
        from .channel_preview import descriptors,inspect
        descriptors(d)
        self.cancel_preview_timer();self.busy=True;self.running_kind="channel_inspector"
        self.channel_inspector_signature=self.current_preview_signature()
        self.status.set("正在读取多通道原始图像及有效ROI直方图…")
        for b in self.work_buttons:b.state(["disabled"])
        def worker():
            try:self.events.put(("channel_inspector",inspect(d)))
            except Exception as exc:self.events.put(("error",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def show_channel_inspector(self,data):
        from .channel_preview_ui import open_inspector
        sig=self.channel_inspector_signature
        def apply(channel,t):
            if self.busy or self.current_preview_signature()!=sig:raise ValueError("任务已变化，请重新打开多通道预览")
            for src in data["channels"]:
                h=hashlib.sha256()
                with Path(src["path"]).open("rb") as f:
                    for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
                if h.hexdigest()!=src["sha256"]:raise ValueError("通道原图已变化，请重新打开预览")
            path=channel["threshold_path"];var,original=self.fields[path]
            if isinstance(original,int) and t!=int(t):raise ValueError("此参数需要整数原始强度")
            var.set(str(int(t)) if isinstance(original,int) else str(t))
            self.cancel_preview_timer();self.safe(self.preview)
        return open_inspector(self.root,data,apply)
    def open_histogram(self):
        d=self.selected_job();path=self.threshold_slider_path
        if not d or path is None:raise ValueError("请选择有主阈值的图像")
        from .preview_histogram import histogram
        # Worker owns disk I/O and histogram; Tk updates stay on main thread.
        self.cancel_preview_timer();self.busy=True;self.running_kind="histogram"
        self.histogram_signature=self.current_preview_signature()
        self.status.set("正在计算原始强度直方图…")
        for b in self.work_buttons:b.state(["disabled"])
        def worker():
            try:self.events.put(("histogram",(histogram(d,path),path)))
            except Exception as exc:self.events.put(("error",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def show_histogram(self,data,path):
        if path not in self.fields:return
        var,original=self.fields[path]
        win=tk.Toplevel(self.root);win.title("原始强度直方图 · 阈值");win.geometry("640x390");win.transient(self.root);win.grab_set()
        ttk.Label(win,text="有效ROI像素："+str(data["pixels"])+" · "+data["unit"],padding=10).pack(anchor="w")
        ttk.Label(win,text="阈值线只表示主参数；最终对象还受算法模式、面积过滤及其他设置影响。",wraplength=600,padding=(10,0)).pack(anchor="w")
        canvas=tk.Canvas(win,bg="#182431",highlightthickness=0,height=230);canvas.pack(fill="both",expand=True,padx=12)
        text=tk.StringVar();ttk.Label(win,textvariable=text,padding=8).pack(anchor="w")
        counts=np.asarray(data["counts"]);edges=data["edges"];lo,hi=edges[0],edges[-1]
        value=tk.StringVar(value=str(var.get()))
        def draw(*args):
            w=max(90,canvas.winfo_width());h=max(90,canvas.winfo_height());left=40;right=w-20;bottom=h-30;top=15
            canvas.delete("all");scaled=np.log1p(counts);peak=max(1.,float(scaled.max()))
            for i,n in enumerate(scaled):
                x=left+(right-left)*i/len(counts);xx=left+(right-left)*(i+1)/len(counts)
                canvas.create_rectangle(x,bottom-n/peak*(bottom-top),xx,bottom,fill="#6ba7b5",outline="")
            canvas.create_text(left,bottom+14,text=f"{lo:g}",fill="white",anchor="w")
            canvas.create_text(right,bottom+14,text=f"{hi:g}",fill="white",anchor="e")
            try:t=float(value.get())
            except ValueError:return
            if np.isfinite(t) and lo<=t<=hi:
                x=left+(right-left)*(t-lo)/(hi-lo);canvas.create_line(x,top,x,bottom,fill="#f5ba6b",width=2)
            text.set("范围 "+str(data["minimum"])+" – "+str(data["maximum"])+"；纵轴 log(1+像素数)")
        def choose(event):
            t=lo+(hi-lo)*max(0,min(1,(event.x-40)/max(1,canvas.winfo_width()-60)))
            if data["unit"]=="purple_score":t=max(.001,t)
            else:t=max(1,t)
            value.set(str(int(round(t))) if isinstance(original,int) else f"{t:.4f}")
        def apply():
            if self.current_preview_signature()!=self.histogram_signature:raise ValueError("任务已变化")
            v=parse_value(value.get(),original,path)
            if not np.isfinite(v) or v<=0 or (data["unit"]=="purple_score" and v>1):raise ValueError("无效阈值")
            var.set(value.get());win.destroy();self.safe(self.preview)
        row=ttk.Frame(win,padding=10);row.pack(fill="x")
        ttk.Label(row,text="阈值").pack(side="left");ttk.Entry(row,textvariable=value,width=16).pack(side="left",padx=6)
        def confirmed():
            try:apply()
            except Exception as exc:messagebox.showerror("阈值",str(exc),parent=win)
        ttk.Button(row,text="应用并预览",command=confirmed).pack(side="right")
        canvas.bind("<Configure>",draw);canvas.bind("<Button-1>",choose);canvas.bind("<B1-Motion>",choose)
        value.trace_add("write",draw);draw()
    def set_roi(self):
        i=self.selected()
        if i is None:raise ValueError("请选择样本")
        c=self.cases[i];a,_=load_rgb_local(c["image"]) if self.assay in RGB else load_plane(c["image"],c.get("image_channel"))
        image=Image.fromarray(a if a.ndim==3 else visualize(a,np.zeros(a.shape,np.int32)))
        from .roi_ui import open_roi
        def apply(box):
            # Explicit None overrides an imported global ROI for this case.
            c["roi"]=box;self.result_dir=None;self.output_map={};self.preview_dir=None;self.refresh();self.status.set("ROI已修改 · 必须重新预览和分析")
        open_roi(self.root,image,c.get("roi",self.config()["settings"].get("roi")),apply)
    def capture_feedback(self):
        if not self.result_dir:raise ValueError("请先载入已完成全批人工复核的原始分析目录")
        from .feedback_library import capture_batch
        folder=filedialog.askdirectory(parent=self.root,title="选择本地人工校正校准库")
        if folder and messagebox.askyesno("校正反馈","保存已确认的校正标签及本地溯源记录，仅用于后续校准，不能当成独立人工参考。继续？",parent=self.root):
            saved=capture_batch(self.result_dir,folder);self.status.set(f"已保存 {len(saved)} 个校准视野")
    def optimization_hub(self):
        from .optimization_hub_ui import open_hub
        return open_hub(self.root,self.config())
    def algorithm_center(self):
        from .algorithm_center_ui import open_center
        def switch(before,after):
            if self.busy or self.config()!=before:raise ValueError("当前任务已改变，请重新打开算法中心")
            self.apply_job(after)
            self.status.set("算法已切换 · 原任务已备份 · 请重新预览")
        return open_center(self.root,self.config(),NAMES,on_switch=switch)
    def adaptive_lab(self):
        from .source_nuclear import SPECIAL_ASSAYS
        if self.assay in ("puncta_pair","tandem"):
            from .pair_ui import open_pair_studio
            open_pair_studio(self.root,self.config())
        elif self.assay in SPECIAL_ASSAYS:
            from .source_studio_ui import open_source_studio
            open_source_studio(self.root,self.config())
        else:
            if self.assay not in ("transwell","colony"):
                messagebox.showinfo("当前实验暂不支持自适应校准","AI 自适应校准目前仅支持 Transwell 和克隆形成。核质比候选分割可在右侧调整参数，并通过单视野预览和下方分析结果表检查；请不要把候选结果当作自动校准结果。",parent=self.root)
                return
            from .adaptive_ui import open_adaptive
            open_adaptive(self.root,self.config())
    def reference_diagnostics(self):
        i=self.selected();folder=self.output_map.get(i)
        if not folder:raise ValueError("请先批量分析或载入结果，并选中视野")
        from .quality_ui import open_diagnostics
        open_diagnostics(self.root,folder)
    def dashboard(self):
        if not self.result_dir:raise ValueError("请先运行批量分析或载入结果")
        from .dashboard import open_dashboard
        open_dashboard(self.root,self.result_dir)
    def open_output(self):
        if not self.result_dir:raise ValueError("尚无分析结果")
        import sys,os,subprocess
        if sys.platform=="win32":os.startfile(str(self.result_dir))
        elif sys.platform=="darwin":subprocess.Popen(["open",str(self.result_dir)])
        else:subprocess.Popen(["xdg-open",str(self.result_dir)])
    def annotation(self,assay):
        if self.busy:return
        from .annotation_ui import open_annotation
        open_annotation(self.root,assay)
    def same_settings(self):
        try:return json.dumps(self.config()["settings"],sort_keys=True,allow_nan=False)==self.running_signature
        except Exception:return False
    def poll(self):
        try:
            while True:
                kind,value=self.events.get_nowait()
                if kind=="progress":self.progress.set(value);continue
                if kind=="ai_result_review":
                    self.finish_ai_result_review(*value);continue
                if kind=="siwc_signin":
                    account,error,state=value;self.siwc_login_busy=False
                    win=state["window"];status=state["status"]
                    if error:
                        if status.winfo_exists():status.set("ChatGPT 登录未完成："+error)
                        messagebox.showerror("Sign in with ChatGPT",error,parent=self.root)
                    else:
                        from . import siwc_chatgpt
                        current=siwc_chatgpt.accounts();mapping={f'{r.get("email") or r.get("subject_hint") or "ChatGPT account"} · {r["client_id"][-8:]}':r["client_id"] for r in current}
                        state["choices"].clear();state["choices"].update(mapping)
                        if state["box"].winfo_exists():state["box"]["values"]=list(mapping)
                        selected=next((label for label,cid in mapping.items() if cid==account["client_id"]),"")
                        if state["choice"].get() is not None:state["choice"].set(selected)
                        if status.winfo_exists():status.set("已连接 ChatGPT："+selected+"。套餐授权与使用额度由 ChatGPT 账号管理。")
                    continue
                self.busy=False;self.cancel_event=None;self.cancel_button.state(["disabled"])
                for b in self.work_buttons:b.state(["!disabled"])
                active=self.running_kind;self.running_kind=None
                if kind=="error":
                    self.status.set("分析失败："+value)
                    if active in ("preview","local_preview"):
                        shutil.rmtree(self.pending_preview_output,ignore_errors=True)
                        self.schedule_preview()
                    else:messagebox.showerror("分析失败",explain_error(value)+"\n\n技术信息："+value,parent=self.root)
                    continue
                if kind=="calibration":
                    self.progress.set(100);self.status.set("联合校准计算完成 · 请逐图检查");self.safe(lambda:self.show_calibration(*value));continue
                if kind=="channel_inspector":
                    if self.current_preview_signature()==self.channel_inspector_signature:
                        self.status.set("多通道显示就绪 · 伪彩色不改变定量");self.show_channel_inspector(value)
                    else:self.status.set("任务已变化，多通道预览已丢弃")
                    continue
                if kind=="histogram":
                    if self.current_preview_signature()==self.histogram_signature:
                        self.status.set("直方图已就绪 · 点击或拖动阈值线");self.show_histogram(*value)
                    else:self.status.set("任务已变化，直方图已丢弃")
                    continue
                if kind=="recommendation":
                    if self.current_preview_signature()!=self.recommendation_signature:
                        self.status.set("参数或视野已变化，已丢弃旧建议");self.schedule_preview();continue
                    self.invalidate_preview();self.recommendation=value;self.settings=copy.deepcopy(value["settings"]);self.make_form()
                    self.status.set("初始建议已应用 · "+", ".join(x["parameter"]+"="+str(x["suggested"]) for x in value["suggestions"]))
                    self.safe(self.preview);continue
                typ,out,n,f=value;self.progress.set(100)
                if typ in ("preview","local_preview"):
                    local=typ=="local_preview"
                    old=self.last_preview_output;self.last_preview_output=None
                    if old and old!=out:shutil.rmtree(old,ignore_errors=True)
                    if n and not f and self.selected()==self.pending_preview_index and self.current_preview_signature()==(self.local_base_signature if local else self.running_preview_signature):
                        self.preview_index=self.pending_preview_index;self.preview_dir=out/"case_00001";self.preview_signature=None if local else self.running_preview_signature;self.last_preview_output=out
                        self.view.set("双图对照");self.safe(self.show_view)
                        m=json.loads((self.preview_dir/"manifest.json").read_text(encoding="utf-8"));metrics=m["metrics"]
                        self.result_dir=self.preview_dir
                        self._show_analysis_results(self.preview_dir,preview=True)
                        self.center_tabs.select(self.results_tab)
                        metric_keys=("candidate_nucleus_count","valid_nc_ratio_count","mean_nc_ratio") if "candidate_nucleus_count" in metrics else ("candidate_cell_count","droplet_candidate_count","red_only_count","double_positive_count") if "candidate_cell_count" in metrics else ("object_count","droplet_candidate_count","red_only_count","double_positive_count")
                        info=" · ".join(f"{k}={metrics[k]}" for k in metric_keys if k in metrics)
                        qc=m.get("effective",{}).get("segmentation_qc",{}).get("flag")
                        self.status.set(("局部预览 · 仅局部诊断，正式ROI未改变 · " if local else "预览完成 · ")+(info+" · " if info else "")+("QC: "+qc+" · " if qc in ("empty","near_full") else "")+"检查叠加或掩膜，满意后运行批量分析")
                    else:
                        shutil.rmtree(out,ignore_errors=True)
                        self.status.set("预览失败或参数已变化 · 旧预览不作为当前结果")
                    if not self.preview_dir and self.view.get()=="原图":self.safe(self.show_view)
                    self.schedule_preview()
                else:
                    log=json.loads((out/"batch_log.json").read_text(encoding="utf-8"))
                    skipped=log.get("cancelled_fields",0)
                    if skipped:
                        self.progress.set(100*(log["expected"]-skipped)/log["expected"])
                        self.status.set(f"已停止 · 成功 {n}，失败 {f-skipped}，未开始 {skipped} · {out}")
                    else:self.status.set(f"完成：成功 {n}，失败 {f} · {out}")
                    self.bind_results(out)
        except queue.Empty:pass
        self.root.after(100,self.poll)
    def close(self):
        if self.ai_review_busy or self.siwc_login_busy:messagebox.showinfo("ChatGPT 操作中","请等待当前登录或复核操作结束后再关闭，以免中断请求。",parent=self.root);return
        if self.busy:messagebox.showinfo("分析中","请待当前本地任务结束后关闭。",parent=self.root);return
        if self.result_dir and self._result_is_temporary(self.result_dir) and not self.result_exported and (Path(self.result_dir)/"results.xlsx").is_file():
            if not messagebox.askyesno("尚未导出的分析结果","本次分析结果仍保存在临时目录，关闭后会清除。要先导出结果再关闭吗？\n\n选择“是”打开导出位置；选择“否”关闭并清除临时结果。",parent=self.root):
                self.cancel_preview_timer();self.display_cache.clear();self.tmp.cleanup();self.root.destroy();return
            self.export_analysis_results()
            if not self.result_exported:return
        self.cancel_preview_timer();self.display_cache.clear();self.tmp.cleanup();self.root.destroy()

def compare_images(raw,overlay):
    if raw.size!=overlay.size:raise ValueError("原图和分割图尺寸不一致")
    raw=raw.convert("RGB");overlay=overlay.convert("RGB")
    raw.thumbnail((1600,1600));overlay=overlay.resize(raw.size,Image.Resampling.BILINEAR)
    w,h=raw.size;result=Image.new("RGB",(2*w+12,h),(24,36,49));result.paste(raw,(0,0));result.paste(overlay,(w+12,0))
    return result

def enable_dpi():
    import sys
    if sys.platform=="win32":
        import ctypes
        try:ctypes.windll.user32.SetProcessDpiAwarenessContext(ctypes.c_void_p(-4))
        except (AttributeError,OSError):pass

def main():
    enable_dpi()
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument("--bioslide-handoff")
    args=parser.parse_args()
    root=tk.Tk();app=Workbench(root)
    if args.bioslide_handoff:root.after(200,lambda:app.safe(lambda:app.import_bioslide(args.bioslide_handoff)))
    else:root.after(200,app.home)
    root.mainloop()
if __name__=="__main__":main()

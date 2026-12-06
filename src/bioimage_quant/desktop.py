"""Lightweight local desktop prototype, no CUDA or model dependencies."""
import queue
import threading
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog
from pathlib import Path
from datetime import datetime
from PIL import Image, ImageTk
from .core import Parameters
from .segmentation import ENGINES
from .advanced_cli import compare
from .assay_dialog import open_dialog
from .workspace import Project, Sample, Review, load_preset, save_preset
from .reporting import export_review, run_batch, restore_review, consolidate_reviewed

class Workbench:
    def __init__(self,root):
        self.root=root
        root.title("BioImage Quant Pro | 科研图像智能定量工作站")
        root.geometry("1200x780")
        self.project=Project(())
        self.review=None
        self.selected=None
        self.busy=False
        self.events=queue.Queue()
        self.photo=None
        self.transform=None
        self.drag_start=None
        self.drag_rect=None
        self.stroke_points=[]
        self.threshold=tk.StringVar(value="0.15")
        self.min_area=tk.StringVar(value="20")
        self.pixel=tk.StringVar(value="")
        self.radius=tk.StringVar(value="5")
        self.engine=tk.StringVar(value="purple")
        self.split=tk.BooleanVar(value=False)
        self.seed=tk.StringVar(value="8")
        self.local_window=tk.StringVar(value="31")
        self.local_offset=tk.StringVar(value="0.02")
        self.hue_low=tk.StringVar(value="125")
        self.hue_high=tk.StringVar(value="179")
        self.max_pixels=16000000
        self.mode=tk.StringVar(value="ROI")
        self.status=tk.StringVar(value="仅支持单帧RGB Transwell；连通区域计数尚未完成生物学验证。")
        self.show_overlay=tk.BooleanVar(value=True)
        toolbar=ttk.Frame(root,padding=6); toolbar.pack(fill="x")
        self.buttons=[]
        for label,action in [("添加图片",self.add),("编辑分组",self.edit),("移除选中",self.remove),("打开项目",self.open_project),("保存项目",self.save_project),("载入参数",self.open_preset),("保存参数",self.save_preset),("批量分析",self.batch),("算法比较",self.compare_algorithms),("常规实验",lambda:open_dialog(self.root))]:
            b=ttk.Button(toolbar,text=label,command=lambda fn=action:self.safe(fn))
            b.pack(side="left",padx=2); self.buttons.append(b)
        panel=ttk.Panedwindow(root,orient="horizontal"); panel.pack(fill="both",expand=True)
        left=ttk.Frame(panel,padding=5); right=ttk.Frame(panel,padding=5)
        panel.add(left,weight=1); panel.add(right,weight=4)
        self.tree=ttk.Treeview(left,columns=("group","rep","field"),show="tree headings",selectmode="browse",height=20)
        self.tree.heading("#0",text="图片"); self.tree.column("#0",width=170)
        for key,label in [("group","分组"),("rep","重复ID"),("field","视野")]:
            self.tree.heading(key,text=label); self.tree.column(key,width=75)
        self.tree.pack(fill="both",expand=True)
        self.tree.bind("<<TreeviewSelect>>",self.on_select)
        settings=ttk.Frame(right); settings.pack(fill="x")
        for label,var in [("阈值",self.threshold),("最小面积 px²",self.min_area),("μm/px (可空)",self.pixel),("画笔 px",self.radius)]:
            ttk.Label(settings,text=label).pack(side="left")
            ttk.Entry(settings,textvariable=var,width=7).pack(side="left",padx=4)
        alg=ttk.Frame(right);alg.pack(fill="x",pady=3)
        ttk.Label(alg,text="分割引擎").pack(side="left")
        ttk.Combobox(alg,textvariable=self.engine,values=ENGINES,state="readonly",width=9).pack(side="left")
        ttk.Checkbutton(alg,text="Watershed",variable=self.split).pack(side="left")
        for name,var in [("种子间距",self.seed),("局部窗口",self.local_window),("偏移",self.local_offset),("H下限",self.hue_low),("H上限",self.hue_high)]:
            ttk.Label(alg,text=name).pack(side="left");ttk.Entry(alg,textvariable=var,width=5).pack(side="left")
        tools=ttk.Frame(right); tools.pack(fill="x",pady=6)
        for label,action in [("预览分割",self.preview),("全图ROI",self.reset_roi),("撤销",self.undo),("确认复核",self.confirm),("导出当前",self.export),("打开复核",self.open_review),("汇总复核",self.consolidate)]:
            b=ttk.Button(tools,text=label,command=lambda fn=action:self.safe(fn))
            b.pack(side="left",padx=2); self.buttons.append(b)
        ttk.Checkbutton(tools,text="轮廓",variable=self.show_overlay,command=self.render).pack(side="left")
        modes=ttk.Frame(right); modes.pack(fill="x")
        for label,value in [("矩形ROI","ROI"),("添加前景","paint"),("擦除/拆分","erase"),("删除连通区域","delete")]:
            ttk.Radiobutton(modes,text=label,variable=self.mode,value=value).pack(side="left")
        self.canvas=tk.Canvas(right,bg="#202020",highlightthickness=0)
        self.canvas.pack(fill="both",expand=True)
        self.canvas.bind("<Configure>",lambda e:self.render())
        self.canvas.bind("<ButtonPress-1>",self.press)
        self.canvas.bind("<B1-Motion>",self.motion)
        self.canvas.bind("<ButtonRelease-1>",self.release)
        ttk.Label(root,textvariable=self.status,wraplength=1100,padding=6).pack(fill="x")
        root.after(100,self.poll)
        root.protocol("WM_DELETE_WINDOW",self.close)
    def safe(self,fn):
        if self.busy: return
        try: fn()
        except Exception as e: messagebox.showerror("操作失败",str(e),parent=self.root)
    def params(self):
        return Parameters(float(self.threshold.get()),int(self.min_area.get()),float(self.pixel.get()) if self.pixel.get().strip() else None,self.engine.get(),self.split.get(),int(self.seed.get()),int(self.local_window.get()),float(self.local_offset.get()),int(self.hue_low.get()),int(self.hue_high.get()),self.max_pixels)
    def update_params(self,p):
        self.threshold.set(str(p.threshold)); self.min_area.set(str(p.min_area)); self.pixel.set("" if p.pixel_size_um is None else str(p.pixel_size_um))
        self.engine.set(p.engine);self.split.set(p.watershed);self.seed.set(str(p.seed_distance));self.local_window.set(str(p.local_window));self.local_offset.set(str(p.local_offset));self.hue_low.set(str(p.hue_low));self.hue_high.set(str(p.hue_high));self.max_pixels=p.max_pixels
    def discard(self):
        return not (self.review and self.review.audit) or messagebox.askyesno("未保存校正","当前复核/校正可能尚未导出，是否继续并丢弃当前会话？",parent=self.root)
    def refresh(self):
        self.selected=None
        self.review=None
        for item in self.tree.get_children(): self.tree.delete(item)
        for i,s in enumerate(self.project.samples):
            self.tree.insert("","end",iid=str(i),text=Path(s.path).name,values=(s.group,s.replicate,s.field))
        self.render()
    def add(self):
        paths=filedialog.askopenfilenames(filetypes=[("Images","*.png *.jpg *.jpeg *.tif *.tiff"),("All","*.*")])
        if not paths: return
        group=simpledialog.askstring("分组","请输入实验分组（建议使用盲法编号）",parent=self.root)
        if not group: return
        rep=simpledialog.askstring("生物学重复","请输入这些视野所属的同一个生物学重复ID；不同重复请分次添加",parent=self.root)
        if not rep: return
        existing={s.field for s in self.project.samples if s.replicate==rep}
        added=[]
        idx=1
        for path in paths:
            while str(idx) in existing: idx+=1
            added.append(Sample(str(Path(path).resolve()),group,rep,str(idx)))
            existing.add(str(idx))
        project=Project(self.project.samples+tuple(added))
        if not self.discard(): return
        self.project=project; self.refresh()
    def edit(self):
        if self.selected is None: raise ValueError("请先选择图片")
        s=self.project.samples[self.selected]
        group=simpledialog.askstring("分组","分组",initialvalue=s.group,parent=self.root)
        if group is None:return
        rep=simpledialog.askstring("重复","重复ID",initialvalue=s.replicate,parent=self.root)
        if rep is None:return
        field=simpledialog.askstring("视野","视野ID",initialvalue=s.field,parent=self.root)
        if field is None:return
        samples=list(self.project.samples); samples[self.selected]=Sample(s.path,group,rep,field)
        project=Project(tuple(samples))
        if self.discard():self.project=project; self.refresh()
    def remove(self):
        if self.selected is None:return
        if not self.discard():return
        self.project=Project(tuple(s for i,s in enumerate(self.project.samples) if i!=self.selected)); self.refresh()
    def open_project(self):
        path=filedialog.askopenfilename(filetypes=[("Project JSON","*.json")])
        if path and self.discard():self.project=Project.load(path); self.refresh()
    def save_project(self):
        path=filedialog.asksaveasfilename(defaultextension=".json")
        if path:self.project.save(path)
    def open_preset(self):
        path=filedialog.askopenfilename(filetypes=[("Preset JSON","*.json")])
        if path:self.update_params(load_preset(path)); self.status.set("参数已载入；点击预览后才会更新当前结果。")
    def save_preset(self):
        path=filedialog.asksaveasfilename(defaultextension=".json")
        if path:save_preset(path,self.params())
    def on_select(self,event=None):
        if self.busy:return
        sel=self.tree.selection()
        if not sel:return
        i=int(sel[0])
        if i==self.selected:return
        if not self.discard():
            if self.selected is not None:self.tree.selection_set(str(self.selected))
            return
        self.selected=i; self.review=None; self.render()
        self.safe(lambda:self.preview(False))
    def preview(self,ask=True,roi=None):
        if self.selected is None:raise ValueError("请先添加并选择图片")
        if ask and not self.discard():return
        self.review=Review(self.project.samples[self.selected],self.params(),roi)
        self.render()
    def reset_roi(self):self.preview()
    def render(self):
        self.canvas.delete("all")
        self.transform=None
        if self.review is None:return
        arr=self.review.overlay() if self.show_overlay.get() else self.review.image
        h,w=arr.shape[:2]
        cw,ch=max(1,self.canvas.winfo_width()),max(1,self.canvas.winfo_height())
        scale=min(cw/w,ch/h,1.0)
        dw,dh=max(1,round(w*scale)),max(1,round(h*scale))
        ox,oy=(cw-dw)//2,(ch-dh)//2
        self.transform=(ox,oy,dw/w,dh/h)
        self.photo=ImageTk.PhotoImage(Image.fromarray(arr).resize((dw,dh),Image.Resampling.NEAREST))
        self.canvas.create_image(ox,oy,image=self.photo,anchor="nw")
        x0,y0,x1,y1=self.review.roi
        sx,sy=dw/w,dh/h
        self.canvas.create_rectangle(ox+x0*sx,oy+y0*sy,ox+x1*sx,oy+y1*sy,outline="#ffff00",width=2)
        _,m=self.review.measure()
        self.status.set(f"分割对象 {m['component_count']} | 阳性面积 {m['positive_area_px2']} px² | ROI占比 {m['positive_area_percent']:.2f}% | {'已复核' if self.review.reviewed else '未复核'} | 当前结果使用已预览参数")
    def point(self,e):
        if not self.transform or not self.review:return None
        ox,oy,sx,sy=self.transform
        h,w=self.review.mask.shape
        return min(w-1,max(0,int((e.x-ox)/sx))),min(h-1,max(0,int((e.y-oy)/sy)))
    def press(self,e):
        if self.busy or not self.review:return
        self.drag_start=(e.x,e.y,self.point(e))
        self.stroke_points=[self.point(e)]
    def motion(self,e):
        if self.busy or not self.drag_start:return
        if self.mode.get() in ("paint","erase"):
            self.stroke_points.append(self.point(e));return
        if self.mode.get()!="ROI":return
        if self.drag_rect:self.canvas.delete(self.drag_rect)
        self.drag_rect=self.canvas.create_rectangle(*self.drag_start[:2],e.x,e.y,outline="yellow",dash=(3,3))
    def release(self,e):
        if self.busy or not self.review or not self.drag_start:return
        start=self.drag_start[2]; self.drag_start=None
        if self.drag_rect:self.canvas.delete(self.drag_rect);self.drag_rect=None
        end=self.point(e)
        if start is None or end is None:return
        def apply():
            mode=self.mode.get()
            if mode=="ROI":
                x0,x1=sorted((start[0],end[0]));y0,y1=sorted((start[1],end[1]))
                if x1-x0<2 or y1-y0<2:return
                self.preview(True,(x0,y0,x1+1,y1+1))
            elif mode=="delete":self.review.delete_component(*end);self.render()
            else:self.review.stroke([*self.stroke_points,end],int(self.radius.get()),mode=="paint");self.render()
        self.safe(apply)
    def undo(self):
        if self.review:self.review.undo();self.render()
    def confirm(self):
        if self.review:self.review.confirm();self.render()
    def export(self):
        if not self.review:raise ValueError("没有分析结果")
        parent=filedialog.askdirectory()
        if parent:
            target=Path(parent)/datetime.now().strftime("review_%Y%m%d_%H%M%S_%f")
            export_review(self.review,target);messagebox.showinfo("导出完成",str(target))
    def open_review(self):
        path=filedialog.askdirectory(title="选择含 manifest.json 的单张结果目录")
        if not path:return
        review,_=restore_review(path)
        matches=[i for i,s in enumerate(self.project.samples) if s==review.sample]
        if not matches:raise ValueError("结果不属于当前项目，请先打开对应项目")
        if not self.discard():return
        self.selected=matches[0]
        self.review=review
        self.update_params(review.params)
        self.tree.selection_set(str(self.selected))
        self.render()
    def consolidate(self):
        if not self.project.samples:raise ValueError("项目无图片")
        parent=filedialog.askdirectory(title="选择存放已确认复核结果子目录的文件夹")
        if not parent:return
        bundles=sorted(p.parent for p in Path(parent).glob("*/manifest.json"))
        if not bundles:raise ValueError("未找到复核结果子目录")
        params=self.params()
        output=filedialog.askdirectory(title="选择汇总输出目录")
        if not output:return
        target=Path(output)/datetime.now().strftime("consolidated_%Y%m%d_%H%M%S_%f")
        records,missing=consolidate_reviewed(self.project,params,bundles,target)
        messagebox.showinfo("汇总完成",f"已复核 {len(records)}；缺失 {len(missing)}。{target}")
    def compare_algorithms(self):
        if self.selected is None:raise ValueError("请先选择图片")
        params=self.params()
        source=self.project.samples[self.selected].path
        if not messagebox.askyesno("算法比较","将使用同一组参数在完整原图上运行10种组合，独立导出，不改变当前复核结果。是否继续？"):return
        reference=None
        if messagebox.askyesno("参考标签","是否已有独立人工标注的整数标签TIFF用于评价？"):
            reference=filedialog.askopenfilename(filetypes=[("TIFF labels","*.tif *.tiff")])
            if not reference:return
        parent=filedialog.askdirectory(title="选择比较输出目录")
        if not parent:return
        target=Path(parent)/datetime.now().strftime("compare_%Y%m%d_%H%M%S_%f")
        self.busy=True
        for b in self.buttons:b.state(["disabled"])
        def worker():
            try:
                rows=compare(source,target,reference,params=params)
                self.events.put(("done",f"已完成 {len(rows)} 种方案；查看 comparison.json 和轮廓图。{target}"))
            except Exception as exc:self.events.put(("error",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def batch(self):
        if not self.project.samples:raise ValueError("项目无图片")
        params=self.params()
        if not messagebox.askyesno("批量分析","将按统一参数、全图ROI自动分析；不会套用当前人工校正。所有结果标记未复核。继续？"):return
        parent=filedialog.askdirectory()
        if not parent:return
        target=Path(parent)/datetime.now().strftime("batch_%Y%m%d_%H%M%S_%f")
        project=self.project
        self.busy=True
        for b in self.buttons:b.state(["disabled"])
        def worker():
            try:
                records,failures=run_batch(project,params,target,lambda i,n:self.events.put(("progress",f"{i}/{n}")))
                self.events.put(("done",f"成功 {len(records)}，失败 {len(failures)}；{target}"))
            except Exception as e:self.events.put(("error",str(e)))
        threading.Thread(target=worker,daemon=True).start()
    def poll(self):
        try:
            while True:
                kind,msg=self.events.get_nowait()
                if kind=="progress":self.status.set("批量处理 "+msg)
                else:
                    self.busy=False
                    for b in self.buttons:b.state(["!disabled"])
                    self.status.set(msg)
                    (messagebox.showinfo if kind=="done" else messagebox.showerror)("批量分析",msg)
        except queue.Empty:pass
        self.root.after(100,self.poll)
    def close(self):
        if self.busy:messagebox.showinfo("批量运行中","请等待当前本地批次结束。");return
        if self.discard():self.root.destroy()

def main():
    root=tk.Tk(); Workbench(root); root.mainloop()
if __name__=="__main__":main()

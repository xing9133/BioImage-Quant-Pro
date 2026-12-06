"""Read-only descriptive result viewer; independent repeats, no automatic hypothesis tests."""
import math
from statistics import mean
from pathlib import Path
import tkinter as tk
from tkinter import ttk
from openpyxl import load_workbook

def read_results(path):
    wb=load_workbook(path,read_only=True,data_only=True)
    try:
        it=iter(wb["Replicates"].values);header=next(it)
        fields=list(header[5:]);rows=[dict(zip(header,r)) for r in it]
        return fields,rows
    finally:wb.close()

def group_values(rows,metric):
    groups={}
    for r in rows:
        g=str(r["group"]);bucket=groups.setdefault(g,{"values":[],"missing":0})
        v=r.get(metric)
        if r.get("complete") is True and type(v) in (int,float) and math.isfinite(v):bucket["values"].append((str(r["replicate"]),float(v)))
        else:bucket["missing"]+=1
    return groups

def open_dashboard(parent,folder):
    metrics,rows=read_results(Path(folder)/"results.xlsx")
    win=tk.Toplevel(parent);win.title("定量结果预览");win.geometry("1040x740");win.minsize(700,500)
    head=ttk.Frame(win,padding=16);head.pack(fill="x")
    ttk.Label(head,text="独立生物学重复 · 结果预览",style="Title.TLabel").pack(anchor="w")
    ttk.Label(head,text="每个点代表一个完整生物学重复；横线为均值。缺失重复不填零，不自动计算显著性。").pack(anchor="w",pady=(5,8))
    metric=tk.StringVar(value=metrics[0] if metrics else "")
    combo=ttk.Combobox(head,textvariable=metric,values=metrics,state="readonly",width=65);combo.pack(anchor="w",fill="x")
    canvas=tk.Canvas(win,bg="white",highlightthickness=0,height=330);canvas.pack(fill="both",expand=True,padx=16)
    table=ttk.Treeview(win,columns=("group","n","missing","mean"),show="headings",height=5)
    for k,title in (("group","分组"),("n","有效独立重复"),("missing","缺失或不完整"),("mean","均值")):table.heading(k,text=title)
    table.pack(fill="x",padx=16,pady=12)
    def render():
        canvas.delete("all");table.delete(*table.get_children())
        groups=group_values(rows,metric.get());w,h=max(1,canvas.winfo_width()),max(1,canvas.winfo_height())
        vals=[v for b in groups.values() for _,v in b["values"]]
        for g,b in groups.items():table.insert("","end",values=(g,len(b["values"]),b["missing"],f"{mean(v for _,v in b['values']):.5g}" if b["values"] else "—"))
        if not vals or w<200 or h<150:canvas.create_text(w/2,h/2,text="无有效数据",fill="#64748b");return
        lo,hi=min(vals),max(vals);pad=max((hi-lo)*.12,abs(lo)*.05,1e-6);lo-=pad;hi+=pad
        left,right,top,bottom=80,w-30,25,h-45
        def y(v):return bottom-(v-lo)/(hi-lo)*(bottom-top)
        for i in range(5):
            v=lo+(hi-lo)*i/4;yy=y(v);canvas.create_line(left,yy,right,yy,fill="#e5eaf0");canvas.create_text(left-8,yy,text=f"{v:.4g}",anchor="e",fill="#64748b")
        step=(right-left)/max(1,len(groups))
        for j,(g,b) in enumerate(groups.items()):
            x=left+step*(j+.5);canvas.create_text(x,bottom+20,text=g[:18],fill="#182b41")
            for k,(_,v) in enumerate(b["values"]):
                xx=x+(((k*7)%11)-5)*min(3,step/30);yy=y(v);canvas.create_oval(xx-4,yy-4,xx+4,yy+4,fill="#087e86",outline="")
            if b["values"]:
                yy=y(mean(v for _,v in b["values"]));canvas.create_line(x-min(22,step/3),yy,x+min(22,step/3),yy,fill="#182b41",width=2)
    combo.bind("<<ComboboxSelected>>",lambda ev:render());canvas.bind("<Configure>",lambda ev:render());render()

"""Optional Tk window for one independent pressure solve. Never used for the timing comparison."""
import math
class Graph:
 def __init__(self,title):
  import tkinter as tk
  self.tk=tk.Tk()
  self.tk.title('双凹坑  ·  独立压力投影')
  self.tk.resizable(True,False)
  self.closed=False
  def close():
   self.closed=True
   self.tk.destroy()
  self.tk.protocol('WM_DELETE_WINDOW',close)
  self.head=tk.Label(self.tk,text=title,font=('Microsoft YaHei UI',13,'bold'),anchor='w',bg='#14344c',fg='white',padx=16,pady=10)
  self.head.pack(fill='x')
  self.c=tk.Canvas(self.tk,width=700,height=330,bg='white',highlightthickness=0)
  self.c.pack(fill='x')
  self.tail=tk.Label(self.tk,anchor='w',font=('Microsoft YaHei UI',10),bg='#eef7f5',fg='#064e56',padx=14,pady=8)
  self.tail.pack(fill='x')
  self.points=[]
  self.tk.update()
 def observe(self,it,value,label):
  if self.closed:return
  if it==0:self.points=[]
  self.points.append((it,float(value),label))
  c=self.c;c.delete('all');right=max(120,((it+39)//40)*40)
  xx=lambda x:76+590*x/right
  yy=lambda z:22+252*(1-math.log10(max(1e-18,z)))/19
  for i in range(0,19,3):
   y=yy(10**-i);c.create_line(76,y,666,y,fill='#dbe6ee');c.create_text(68,y,anchor='e',text='1e−'+str(i),fill='#516f84')
  for i in range(5):c.create_text(xx(right*i/4),291,text=str(right*i//4),fill='#516f84')
  c.create_text(372,314,text='共轭梯度迭代次数',fill='#234860')
  y=yy(2.e-10);c.create_line(76,y,666,y,fill='#b54c22',dash=(4,3));c.create_text(663,y-10,text='2 × 10⁻¹⁰',anchor='e',fill='#b54c22')
  last=None
  for k,val,kind in self.points:
   x,y=xx(k),yy(val);color='#007964' if kind in ('主求解','终值') else '#3659ac'
   if last:c.create_line(*last,x,y,fill=color,width=2)
   c.create_oval(x-2,y-2,x+2,y+2,fill=color,outline=color);last=(x,y)
  self.tail.configure(text=f'{label}   第 {it} 次   相对残差 {value:.3e}    终值按高低两部分复核')
  self.tk.update()
 def hold(self):
  if not self.closed:self.tk.mainloop()

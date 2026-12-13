using System;
using System.Collections.Generic;
public class Splice {
 static int Base(char c){return "TCAG".IndexOf(c);}
 static int Code(string v,int j,int len){
  int h=0;
  for(int i=j;i<j+len;i++){int b=Base(v[i]); if(b<0)return -1; h=4*h+b;} return h;
 }
 static int Add(char a,char b){return a=='*'?-100000:(a==b?3:-3);}
 public static string Local(string v,string q){
  const string aa="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
  int n=v.Length+1,m=q.Length,best=0,bi=0,bj=0;
  int[] prev=new int[n],cur=new int[n],trace=new int[n*(m+1)];
  int[] cod=new int[n]; for(int j=3;j<n;j++)cod[j]=Code(v,j-3,3);
  for(int i=1;i<=m;i++){
   int[][] scores={new int[1],new int[4],new int[16]};
   int[][] starts={new int[1],new int[4],new int[16]};
   for(int j=3;j<n;j++){
    int x=cod[j]<0?0:prev[j-3]+Add(aa[cod[j]],q[i-1]),p=-1;
    if(prev[j]-7>x){x=prev[j]-7;p=-2;}
    if(cod[j]>=0 && aa[cod[j]]!='*' && cur[j-3]-7>x){x=cur[j-3]-7;p=-3;}
    for(int r=0;r<=2;r++){
     int a=j-3+r,d=a-40;
     if(d<r)continue;
     if(v[d]=='G' && v[d+1]=='T'){
      int h=Code(v,d-r,r);
      if(h>=0 && prev[d-r]>scores[r][h]){scores[r][h]=prev[d-r];starts[r][h]=d-r;}
     }
     if(v[a-2]!='A'||v[a-1]!='G')continue;
     int suffix=Code(v,a,3-r); if(suffix<0)continue;
     for(int h=0;h<scores[r].Length;h++){
      int y=scores[r][h]-12+Add(aa[(h<<(6-2*r))+suffix],q[i-1]);
      if(y>x){x=y;p=starts[r][h]*3+r+1;}
     }
    }
    cur[j]=Math.Max(x,0);trace[i*n+j]=x>0?p:0;
    if(x>best){best=x;bi=i;bj=j;}
   }
   var temp=prev;prev=cur;cur=temp;
  }
  int row=bi,col=bj,ins=0,del=0;
  var gaps=new List<string>();
  while(row>0&&col>0){
   int t=trace[row*n+col];if(t==0)break;
   if(t==-3){ins++;col-=3;continue;}
   if(t==-2)del++;
   if(t==-1)col-=3;
   if(t>0){int r=(t-1)%3,k=(t-1)/3;gaps.Add((k+r)+","+(col-3+r));col=k;}
   row--;
  }
  gaps.Reverse();
  return String.Join("\t",best,row,bi,col,bj,ins,del,String.Join(";",gaps));
 }
}

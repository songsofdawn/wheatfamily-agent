import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const f='projects/SDR/phase06g_4/',w=Workbook.create(),info=JSON.parse(await fs.readFile(f+'logs/workbook.json','utf8'));
for (const [i,d] of info.entries()){
 const id='S'+(i+1),s=w.worksheets.add(id),n=d.header.length,m=d.data.length;
 const rng=(r,c,h,l)=>s.getRangeByIndexes(r,c,h,l);
 s.showGridLines=false;
 const all=rng(0,0,m+6,n+1);
 all.format.font={name:'Helvetica Neue',size:10,color:'#1D3343'};
 all.format.verticalAlignment='center';all.format.rowHeight=14;
 rng(0,0,m+6,1).format.columnWidth=2.83203125;
 for(let j=0;j<n;j++){
  let width=Math.max(12, d.header[j].length+5,...d.data.map(row=>String(row[j]).length*1.2+4));
  rng(0,j+1,m+6,1).format.columnWidth=Math.max(j===0?19:12,width);
 }
 for(let [r,v] of [[1,d.title],[2,id],[4,'Source   /   '+d.source]]){
  let a=rng(r,1,1,n);a.merge();s.getCell(r,1).values=[[v]];a.format.horizontalAlignment='left';
  a.format.font={name:'Helvetica Neue',size:r===1?14:10,bold:r===1,color:r===1?'#183548':'#526B78'};
  if (r===1){a.format.rowHeight=24;a.format.borders={bottom:{style:'thin',color:'#326782'}}}
 }
 const head=rng(5,1,1,n);head.values=[d.header];head.format.fill='#F2F2F2';head.format.font={name:'Helvetica Neue',size:10,bold:true,color:'#193245'};head.format.horizontalAlignment='center';
 rng(6,1,m,n).values=d.data;
 if(i===8||i===9)rng(6,i===8?5:3,m,i===8?1:3).format.horizontalAlignment='center';
 s.freezePanes.freezeRows(6);
}
w.recalculate();
const check=await w.inspect({kind:'table',range:'S7!B6:I9',include:'values,formulas',maxChars:1400});
await fs.writeFile(f+'logs/inspection.json',JSON.stringify(check));
for(const [i,d] of info.entries()){
 let id='S'+(i+1),blob=await w.render({sheetName:id,range:'A1:'+String.fromCharCode(65+d.header.length)+'10',scale:1,format:'png'});
 await fs.writeFile(f+'qa/'+id+'.png',new Uint8Array(await blob.arrayBuffer()));
}
await (await SpreadsheetFile.exportXlsx(w)).save(f+'Supplementary_Tables.xlsx');

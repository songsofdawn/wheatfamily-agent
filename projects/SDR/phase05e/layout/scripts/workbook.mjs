import fs from 'node:fs/promises';
import path from 'node:path';
import {createRequire} from 'node:module';
import {pathToFileURL,fileURLToPath} from 'node:url';
const base=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const require=createRequire(path.join(path.dirname(process.execPath),'../runtime.js'));
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')));
const wb=Workbook.create();
const specs=JSON.parse(await fs.readFile(path.join(base,'figure_data/workbook.json'),'utf8'));
for (const {name,title,source,labels,data} of specs) {
 const sh=wb.worksheets.add(name),m=labels.length,n=data.length;
 sh.showGridLines=false;
 const range=(r,c,h,w)=>sh.getRangeByIndexes(r,c,h,w);
 range(0,0,5+n,1).format.columnWidth=2.83;
 const all=range(1,1,n+4,m);
 all.format.font={name:'Helvetica Neue',size:10,color:'#233B50'};
 all.format.verticalAlignment='center';
 all.format.rowHeight=14;
 const heading=range(1,1,1,m); heading.merge(); heading.values=[['Table '+name+'   /   '+title]];
 heading.format.font={name:'Helvetica Neue',size:14,bold:true,color:'#13354C'};heading.format.rowHeight=25;heading.format.borders={bottom:{style:'thin',color:'#789BAC'}};
 const src=range(2,1,1,m);src.merge();src.values=[['Source   '+source+'     •     Full precision and definitions in index.tsv and fields.tsv']];
 src.format.font={name:'Helvetica Neue',size:10,color:'#455F72'};src.format.rowHeight=18;
 const header=range(4,1,1,m);header.values=[labels];header.format.fill='#DDE9EF';header.format.font={name:'Helvetica Neue',size:10,bold:true,color:'#15384A'};
 range(5,1,n,m).values=data;
 for (let i=0;i<m;i++) {
  const vals=data.map(r=>r[i]),numeric=vals.some(v=>typeof v==='number');
  const w=Math.max(13,labels[i].length*1.22+3,...vals.map(x=>typeof x==='number'?13:String(x).length*1.18+3));
  const col=range(4,i+1,n+1,1);
  col.format.columnWidth=Math.ceil(w);col.format.horizontalAlignment=numeric?'right':(i>0&&data.some(row=>typeof row[i-1]==='number')?'center':'left');
  if(numeric)range(5,i+1,n,1).setNumberFormat(vals.some(v=>typeof v==='number'&&!Number.isInteger(v))?'0.0000':'#,##0');
 }
 sh.freezePanes.freezeRows(5);
 const snap=await wb.render({sheetName:name,range:'A1:'+String.fromCharCode(65+m)+Math.min(12,n+5),scale:1,format:'png'});
 await fs.writeFile(path.join(base,'qa','sheet'+name+'.png'),new Uint8Array(await snap.arrayBuffer()));
}
wb.recalculate();
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#VALUE!|#DIV/0!|#NAME\\?|#N/A',options:{useRegex:true,maxResults:5}})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(path.join(base,'supplement/Tables_S1-S9.xlsx'));


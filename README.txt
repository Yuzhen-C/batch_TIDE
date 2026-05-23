使用方法
根据Github指引安装上TIDE所需的所有R包
使用该仓库首先将control组和sample组的ab1文件命好名（尽量简单有序），再移入control和sample文件夹。
接着准备表头如metadata_template.csv或testdata_template.csv的csv文件。
默认参数应为
seqstart	seqend	maxshift	p.threshold
100	700	10	0.001
再在终端中输入如下指令（如未建立输出文件夹则会按参数中的名称建立输出文件夹）
 & "C:\Program Files\R\R-4.4.1\bin\Rscript.exe" batch_tide.R metadata.csv batch_outputX
manta_dir="/lustre/scratch119/realdata/mdt1/team267/kg8/projects/sv_calling/msg/2022-02-09/PostStage1/1_individual_calls/*/results/variants/tumorSV.vcf.gz"

for i in `ls $manta_dir`
do
name=`echo $i|cut -d "/" -f14`
echo $name
new_file=$name".vcf.gz"
cp $i ./$new_file
gunzip $new_file
done

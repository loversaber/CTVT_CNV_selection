from sys import argv

class SNPdata:
    def __init__(self,sample_name,data_format,data):
        self.sample_name=sample_name
        data=data.split(":")
        self.data_names=data_format.split(":")
        self.data=dict(zip(self.data_names,data))

    def get_names(self):
        return self.data_names

    def get(self,id_):#id in format 
        return self.data.get(id_)

    def print_data(self):
        for name in self.data_names:
            info=self.get(name)
            print(f"{name}={info}")

class VCF:
    def __init__(self,vcf_filename):
        self.file_handle=open(vcf_filename)
        self.header=[]
        for line in self.file_handle:
            if line.statswith("##"):
                self.header.append(line)
            else:
                break
        self.header="".join(self.header)
        self.column_names=line.rstrip().split('\t')
        self.column_names[0]=self.column_names[0].strip('#')

    def print_header(self):
        print(self.header)

    def print_column_names(self):
        print(self.column_names)

    def process_line(self):
        line=self.file_handle.readline()
        fields=line.rstrip().split('\t')
        data_info=fields[7]
        data_format=fields[8]
        sample_names=self.column_names[9:]

        counts=Counter()
        for sample_name,data in zip(sample_names,fields[9:]):
            snp_data=SNPdata(sample_name, data_format, data)



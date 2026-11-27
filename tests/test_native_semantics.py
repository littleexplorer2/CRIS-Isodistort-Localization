"""Evidence-index counterexamples; no scientific model or native execution."""
import struct
import unittest
from tools.map_native_semantics import ElfBytes, assembly_records, transfer


class EvidenceIndexTests(unittest.TestCase):
    def test_wrapped_bytes_are_not_lost(self):
        text='  401000:\t48 b8 01 02 03 04 05 \tmovabs $0x807060504030201,%rax\n  401007:\t06 07 08 \n'
        rows=assembly_records(text)
        self.assertEqual(sum(len(r['bytes']) for r in rows),10)
        self.assertEqual(rows[1]['instruction'],'')

    def test_indirect_comment_is_not_direct_destination(self):
        row=transfer('call *0x10(%rip) # 401000 <slot>')
        self.assertEqual(row['kind'],'indirect_or_unresolved')
        self.assertIsNone(row['target'])
        self.assertEqual(transfer('jmp 401020 <foo+0x20>')['target'],'0x401020')
        self.assertEqual(transfer('bnd callq 401030 <foo>')['opcode'],'callq')
        self.assertIsNone(transfer('mov %rax,%rbx'))

    def test_bss_is_not_file_data(self):
        raw=bytearray(160); raw[:6]=b'\x7fELF\x02\x01'
        struct.pack_into('<Q',raw,32,64); struct.pack_into('<HH',raw,54,56,1)
        struct.pack_into('<IIQQQQQQ',raw,64,1,5,128,0x400000,0,32,64,4096)
        elf=ElfBytes(raw)
        self.assertEqual(elf.read(0x400000,32),bytes(32))
        with self.assertRaises(ValueError): elf.read(0x40001f,2)
        with self.assertRaises(ValueError): elf.read(0x400020,1)

    def test_empty_disassembly_is_not_coverage(self):
        with self.assertRaises(ValueError): assembly_records('header only')
